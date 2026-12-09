/*
 * V2000 molblock parsing, editing and serialisation.
 *
 * RDKit.js exposes no RWMol, so every structural edit this port needs —
 * neutralising a charge, dropping an isotope label, mutating an element for
 * the attribution engine — goes through the molblock: read it from RDKit,
 * change it as text, hand it back to RDKit to re-parse and re-sanitise.
 *
 * Classic script, dual-loaded (worker via importScripts, test page via a
 * script tag). Everything here is pure string <-> object work with no RDKit
 * dependency, so it is fully testable without WebAssembly.
 *
 * V2000 is a fixed-column format:
 *
 *   line 0        title
 *   line 1        program line
 *   line 2        comment
 *   line 3        counts:   aaabbb...vvvvvv     atoms 0-2, bonds 3-5
 *   atom block    xxxxxxxxxxyyyyyyyyyyzzzzzzzzzz aaaddccc...
 *                 x 0-9, y 10-19, z 20-29, space 30, symbol 31-33,
 *                 mass diff 34-35, charge code 36-38
 *   bond block    111222tttsss...                a 0-2, b 3-5, type 6-8,
 *                                                stereo 9-11
 *   properties    M  CHG / M  ISO / ... / M  END
 */
(function (scope) {
    "use strict";

    const WISP = (scope.WISP = scope.WISP || {});

    /**
     * Neutral valences used to decide whether a charge can be removed.
     * Only the organic subset matters here; anything absent is treated as
     * un-neutralisable, which is the safe direction.
     */
    const DEFAULT_VALENCE = {
        H: 1, B: 3, C: 4, N: 3, O: 2, F: 1,
        Si: 4, P: 3, S: 2, Cl: 1, Br: 1, I: 1,
    };

    /** Legacy atom-block charge codes (superseded by "M  CHG" lines). */
    const LEGACY_CHARGE = { 0: 0, 1: 3, 2: 2, 3: 1, 4: 0, 5: -1, 6: -2, 7: -3 };

    function pad(value, width) {
        return String(value).padStart(width, " ");
    }

    function intAt(line, start, end) {
        const slice = line.slice(start, end).trim();
        const n = parseInt(slice, 10);
        return Number.isFinite(n) ? n : 0;
    }

    /**
     * Parse a V2000 molblock.
     * @param {string} text
     * @returns {{
     *   header: string[], countsLine: string, atoms: object[], bonds: object[],
     *   props: string[], valid: boolean
     * }}
     */
    function parse(text) {
        const lines = String(text || "").split(/\r?\n/);
        const empty = { header: [], countsLine: "", atoms: [], bonds: [], props: [], valid: false };
        if (lines.length < 4) return empty;

        const countsLine = lines[3];
        const nAtoms = intAt(countsLine, 0, 3);
        const nBonds = intAt(countsLine, 3, 6);
        if (nAtoms <= 0 || lines.length < 4 + nAtoms + nBonds) return empty;

        const atoms = [];
        for (let i = 0; i < nAtoms; i++) {
            const line = lines[4 + i];
            atoms.push({
                x: line.slice(0, 10),
                y: line.slice(10, 20),
                z: line.slice(20, 30),
                symbol: line.slice(31, 34).trim(),
                massDiff: intAt(line, 34, 36),
                chargeCode: intAt(line, 36, 39),
                rest: line.slice(39),
            });
        }

        const bonds = [];
        for (let i = 0; i < nBonds; i++) {
            const line = lines[4 + nAtoms + i];
            bonds.push({
                a: intAt(line, 0, 3),      // 1-indexed, as in the file
                b: intAt(line, 3, 6),
                order: intAt(line, 6, 9),
                stereo: intAt(line, 9, 12),
                rest: line.slice(12),
            });
        }

        const props = [];
        for (let i = 4 + nAtoms + nBonds; i < lines.length; i++) {
            const line = lines[i];
            if (line.trim() === "M  END") break;
            if (line.trim() !== "") props.push(line);
        }

        return {
            header: lines.slice(0, 3),
            countsLine,
            atoms,
            bonds,
            props,
            valid: true,
        };
    }

    /**
     * Serialise back to a molblock. Column positions are rebuilt rather than
     * patched, so an edited structure always comes out well formed.
     * @param {any} mol
     */
    function serialize(mol) {
        const out = [];
        const header = mol.header.length === 3 ? mol.header : ["", "     WISP-JS          2D", ""];
        out.push(...header);

        const counts =
            pad(mol.atoms.length, 3) +
            pad(mol.bonds.length, 3) +
            (mol.countsLine ? mol.countsLine.slice(6) : "  0  0  0  0  0  0  0  0999 V2000");
        out.push(counts);

        for (const atom of mol.atoms) {
            out.push(
                atom.x +
                    atom.y +
                    atom.z +
                    " " +
                    atom.symbol.padEnd(3, " ") +
                    pad(atom.massDiff, 2) +
                    pad(atom.chargeCode, 3) +
                    (atom.rest || "")
            );
        }

        for (const bond of mol.bonds) {
            out.push(
                pad(bond.a, 3) + pad(bond.b, 3) + pad(bond.order, 3) + pad(bond.stereo, 3) + (bond.rest || "")
            );
        }

        for (const prop of mol.props) out.push(prop);
        out.push("M  END");
        return out.join("\n");
    }

    /**
     * Charges per atom index (0-based), taking "M  CHG" lines as authoritative
     * and falling back to the legacy atom-block codes.
     *
     * "M  CHG" lines look like:  M  CHG  2   3  -1   7   1
     * @param {any} mol
     * @returns {Map<number, number>}
     */
    function getCharges(mol) {
        /** @type {Map<number, number>} */
        const charges = new Map();

        mol.atoms.forEach((atom, i) => {
            const legacy = LEGACY_CHARGE[atom.chargeCode];
            if (legacy) charges.set(i, legacy);
        });

        let sawChgLine = false;
        for (const line of mol.props) {
            if (!line.startsWith("M  CHG")) continue;
            if (!sawChgLine) {
                // A CHG line replaces the legacy interpretation entirely.
                charges.clear();
                sawChgLine = true;
            }
            const fields = line.slice(6).trim().split(/\s+/).map(Number);
            const count = fields[0];
            for (let k = 0; k < count; k++) {
                const idx = fields[1 + k * 2];
                const value = fields[2 + k * 2];
                if (Number.isFinite(idx) && Number.isFinite(value) && value !== 0) {
                    charges.set(idx - 1, value);
                }
            }
        }
        return charges;
    }

    /**
     * Replace every charge annotation with the given map (0-based indices).
     * Writes at most 8 pairs per line, as the format requires.
     * @param {any} mol
     * @param {Map<number, number>} charges
     */
    function setCharges(mol, charges) {
        mol.props = mol.props.filter((line) => !line.startsWith("M  CHG"));
        mol.atoms.forEach((atom) => {
            atom.chargeCode = 0;
        });

        const entries = Array.from(charges.entries()).filter(([, v]) => v !== 0);
        entries.sort((a, b) => a[0] - b[0]);

        for (let i = 0; i < entries.length; i += 8) {
            const chunk = entries.slice(i, i + 8);
            let line = "M  CHG" + pad(chunk.length, 3);
            for (const [idx, value] of chunk) line += pad(idx + 1, 4) + pad(value, 4);
            mol.props.push(line);
        }
        return mol;
    }

    /** Drop every isotope label: "M  ISO" lines and the atom-block mass diff. */
    function removeIsotopes(mol) {
        mol.props = mol.props.filter((line) => !line.startsWith("M  ISO"));
        mol.atoms.forEach((atom) => {
            atom.massDiff = 0;
        });
        return mol;
    }

    /** Zero every bond stereo flag (wedge/hash), removing drawn chirality. */
    function clearBondStereo(mol) {
        mol.bonds.forEach((bond) => {
            bond.stereo = 0;
        });
        return mol;
    }

    /**
     * Sum of bond orders at an atom (0-based). Aromatic bonds (type 4) count
     * as 1.5 and the total is rounded up, which is the conservative choice
     * when deciding whether a neutral valence is reachable.
     * @param {any} mol
     * @param {number} index
     */
    function bondOrderSum(mol, index) {
        let sum = 0;
        for (const bond of mol.bonds) {
            if (bond.a - 1 !== index && bond.b - 1 !== index) continue;
            sum += bond.order === 4 ? 1.5 : bond.order;
        }
        return Math.ceil(sum);
    }

    /**
     * Indices (0-based) of the atoms bonded to `index`.
     * @param {any} mol
     * @param {number} index
     */
    function neighbourIndices(mol, index) {
        const out = [];
        for (const bond of mol.bonds) {
            if (bond.a - 1 === index) out.push(bond.b - 1);
            else if (bond.b - 1 === index) out.push(bond.a - 1);
        }
        return out;
    }

    /**
     * Change an atom's element. Used by the attribution engine, which mutates
     * each atom in turn and asks RDKit whether the result is still a molecule.
     * @param {any} mol
     * @param {number} index 0-based
     * @param {string} symbol
     */
    function setAtomSymbol(mol, index, symbol) {
        if (index < 0 || index >= mol.atoms.length) return mol;
        mol.atoms[index].symbol = symbol;
        return mol;
    }

    /** @param {any} mol @param {number} index 0-based */
    function getAtomSymbol(mol, index) {
        const atom = mol.atoms[index];
        return atom ? atom.symbol : null;
    }

    /**
     * Charges that can be removed, approximating RDKit's Uncharger.
     *
     * Two rules, both needed:
     *
     * 1. **Valence must allow it.** A carboxylate [O-] has one bond and oxygen
     *    tolerates two, so it becomes -OH. A quaternary [N+] has four bonds and
     *    nitrogen tolerates three, so it must keep its charge.
     *
     * 2. **A charge bonded to an opposite charge is structural, not a salt.**
     *    A nitro group is written [N+](=O)[O-]; the oxygen passes rule 1, but
     *    stripping its charge yields [N+](=O)O, which is a different and wrong
     *    molecule. The same applies to N-oxides, azides and ylides. Charges
     *    that are *separated* — a zwitterion, or a genuine counter-ion — are
     *    still neutralised, which is what ChargeParent does.
     *
     * Rule 2 was added after a parity run against Python flagged 12 of 200
     * molecules, every one of them a nitro compound.
     *
     * @param {any} mol
     * @returns {number[]} 0-based atom indices
     */
    function neutralisableAtoms(mol) {
        const charges = getCharges(mol);
        const out = [];

        for (const [index, charge] of charges) {
            if (charge === 0) continue;
            const atom = mol.atoms[index];
            if (!atom) continue;

            const valence = DEFAULT_VALENCE[atom.symbol];
            if (valence === undefined) continue;
            if (bondOrderSum(mol, index) > valence) continue;

            // rule 2: skip one half of a bonded +/- pair
            const pairedWithOpposite = neighbourIndices(mol, index).some((n) => {
                const other = charges.get(n) || 0;
                return other !== 0 && Math.sign(other) !== Math.sign(charge);
            });
            if (pairedWithOpposite) continue;

            out.push(index);
        }
        return out.sort((a, b) => a - b);
    }

    /** Remove every charge that `neutralisableAtoms` allows. */
    function neutralise(mol) {
        const charges = getCharges(mol);
        const removable = new Set(neutralisableAtoms(mol));
        const kept = new Map();
        for (const [index, charge] of charges) {
            if (!removable.has(index)) kept.set(index, charge);
        }
        return { mol: setCharges(mol, kept), removed: removable.size };
    }

    WISP.molblock = {
        DEFAULT_VALENCE,
        LEGACY_CHARGE,
        parse,
        serialize,
        getCharges,
        setCharges,
        removeIsotopes,
        clearBondStereo,
        bondOrderSum,
        neighbourIndices,
        setAtomSymbol,
        getAtomSymbol,
        neutralisableAtoms,
        neutralise,
    };
})(self);

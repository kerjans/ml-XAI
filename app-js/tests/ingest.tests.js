/* global group, test, ok, eq, deepEq, WISP */
/*
 * Tests for src/shared/ingest.js.
 *
 * Nothing here needs RDKit: anything that must decide whether a string is a
 * molecule takes a callback, so these run instantly and deterministically.
 */
(function () {
    "use strict";

    const ing = WISP.ingest;

    /** Treat anything made only of CNOPScl()=#1-9 as a "molecule". */
    const fakeIsMolecule = (s) => /^[CNOPSFclBrI()=#@+\-\[\]0-9]+$/i.test(s) && /[A-Za-z]/.test(s);

    // ------------------------------------------------------------- helpers

    group("helpers");

    test("stripBom removes a leading BOM only", () => {
        eq(ing.stripBom("﻿name,value"), "name,value");
        eq(ing.stripBom("name,value"), "name,value");
        eq(ing.stripBom("a﻿b"), "a﻿b");
    });

    test("isBlank treats whitespace and null as blank", () => {
        ok(ing.isBlank(""));
        ok(ing.isBlank("   "));
        ok(ing.isBlank(null));
        ok(ing.isBlank(undefined));
        ok(!ing.isBlank("0"));
    });

    test("isNumeric rejects blanks and non-numbers", () => {
        ok(ing.isNumeric("1"));
        ok(ing.isNumeric(" -2.5 "));
        ok(ing.isNumeric("1e5"));
        ok(!ing.isNumeric(""));
        ok(!ing.isNumeric("   "));
        ok(!ing.isNumeric("abc"));
        ok(!ing.isNumeric("NaN"), "NaN is not a usable target value");
        ok(!ing.isNumeric(null));
    });

    test("uniqueColumns disambiguates duplicates and blanks", () => {
        deepEq(ing.uniqueColumns(["a", "b", "a", "", "a"]), ["a", "b", "a_2", "column_4", "a_3"]);
    });

    test("mulberry32 is deterministic for a given seed", () => {
        const a = ing.mulberry32(42);
        const b = ing.mulberry32(42);
        eq(a(), b());
        eq(a(), b());
    });

    // ------------------------------------------------------------ sniffing

    group("format detection");

    test("isSdf detects a record terminator", () => {
        ok(ing.isSdf("foo\nbar\n$$$$\n"));
        ok(!ing.isSdf("a,b\n1,2\n"));
    });

    test("sniffDelimiter finds comma, tab and semicolon", () => {
        eq(ing.sniffDelimiter("a,b,c\n1,2,3\n"), ",");
        eq(ing.sniffDelimiter("a\tb\tc\n1\t2\t3\n"), "\t");
        eq(ing.sniffDelimiter("a;b;c\n1;2;3\n"), ";");
    });

    test("sniffDelimiter is not fooled by commas inside quoted fields", () => {
        // A tab file whose cells contain commas: the Python order would have
        // picked "," and produced one column.
        eq(ing.sniffDelimiter('name\tsmiles\nfoo, bar\tCCO\nbaz, qux\tCCN\n'), "\t");
    });

    test("sniffDelimiter requires consistency across lines", () => {
        // Semicolons are consistent (3 fields); commas are not.
        eq(ing.sniffDelimiter("a;b;c\nx,y;z;w\n"), ";");
    });

    // -------------------------------------------------------------- CSV

    group("delimited parsing");

    test("parseDelimited reads a simple CSV", () => {
        const out = ing.parseDelimited("name,value\nfoo,1\nbar,2\n");
        deepEq(out.columns, ["name", "value"]);
        eq(out.rows.length, 2);
        eq(out.rows[0].name, "foo");
        eq(out.rows[1].value, "2");
        eq(out.format, "csv");
    });

    test("parseDelimited handles quoted fields containing the delimiter", () => {
        const out = ing.parseDelimited('name,smiles\n"Smith, John",CCO\n');
        eq(out.rows.length, 1);
        eq(out.rows[0].name, "Smith, John");
        eq(out.rows[0].smiles, "CCO");
    });

    test("parseDelimited handles quoted newlines", () => {
        const out = ing.parseDelimited('a,b\n"line1\nline2",2\n');
        eq(out.rows.length, 1);
        eq(out.rows[0].a, "line1\nline2");
    });

    test("parseDelimited handles CRLF", () => {
        const out = ing.parseDelimited("a,b\r\n1,2\r\n");
        eq(out.rows.length, 1);
        eq(out.rows[0].b, "2");
    });

    test("parseDelimited strips a BOM from the first header", () => {
        const out = ing.parseDelimited("﻿name,value\nfoo,1\n");
        deepEq(out.columns, ["name", "value"]);
    });

    test("parseDelimited drops fully blank rows and pads short ones", () => {
        const out = ing.parseDelimited("a,b,c\n1,2,3\n\n4,5\n");
        eq(out.rows.length, 2);
        eq(out.rows[1].c, "", "missing trailing cell becomes empty, not undefined");
    });

    test("parseDelimited reports tab format", () => {
        eq(ing.parseDelimited("a\tb\n1\t2\n").format, "tsv");
    });

    // -------------------------------------------------------------- SDF

    group("SDF parsing");

    const SDF = [
        "mol-one",
        "  RDKit          2D",
        "",
        "  2  1  0  0  0  0  0  0  0  0999 V2000",
        "    0.0000    0.0000    0.0000 C   0  0",
        "    1.0000    0.0000    0.0000 O   0  0",
        "  1  2  1  0",
        "M  END",
        "> <logP>",
        "1.25",
        "",
        "> <name>",
        "methanol-ish",
        "",
        "$$$$",
        "mol-two",
        "  RDKit          2D",
        "",
        "  1  0  0  0  0  0  0  0  0  0999 V2000",
        "    0.0000    0.0000    0.0000 C   0  0",
        "M  END",
        "> <logP>",
        "2.50",
        "",
        "$$$$",
        "",
    ].join("\n");

    const fakeMolblockToSmiles = (block) => (block.includes("M  END") ? "CO" : null);

    test("parseSdf splits records and extracts data fields", () => {
        const out = ing.parseSdf(SDF, fakeMolblockToSmiles);
        eq(out.rows.length, 2);
        eq(out.rows[0].logP, "1.25");
        eq(out.rows[0].name, "methanol-ish");
        eq(out.rows[1].logP, "2.50");
        eq(out.format, "sdf");
    });

    test("parseSdf derives a smiles column and the title line", () => {
        const out = ing.parseSdf(SDF, fakeMolblockToSmiles);
        eq(out.rows[0].smiles, "CO");
        eq(out.rows[0]._Name, "mol-one");
        ok(out.columns.includes("smiles"));
        ok(out.columns.includes("logP"));
    });

    test("parseSdf skips records with no M END and counts them", () => {
        const broken = "junk\nmore junk\n$$$$\n" + SDF;
        const out = ing.parseSdf(broken, fakeMolblockToSmiles);
        eq(out.rows.length, 2);
        eq(out.failedRecords, 1);
    });

    test("parseSdf skips records whose molblock will not parse", () => {
        const out = ing.parseSdf(SDF, () => null);
        eq(out.rows.length, 0);
        eq(out.failedRecords, 2);
    });

    test("parseDataset dispatches on content", () => {
        eq(ing.parseDataset("a,b\n1,2\n").format, "csv");
        eq(ing.parseDataset(SDF, { molblockToSmiles: fakeMolblockToSmiles }).format, "sdf");
    });

    // ------------------------------------------------------ column inference

    group("column inference");

    const rows = [
        { id: "1", smiles: "CCO", other: "hello", y: "1.5", flag: "0" },
        { id: "2", smiles: "CCN", other: "world", y: "2.5", flag: "1" },
        { id: "3", smiles: "c1ccccc1", other: "again", y: "3.5", flag: "0" },
    ];
    const columns = ["id", "smiles", "other", "y", "flag"];

    test("sniffSmilesColumns finds molecule-like columns", () => {
        const found = ing.sniffSmilesColumns(rows, columns, fakeIsMolecule);
        ok(found.includes("smiles"), "smiles column detected");
        ok(!found.includes("other"), "prose column rejected");
    });

    test("sniffNumericColumns finds numeric columns", () => {
        const found = ing.sniffNumericColumns(rows, columns);
        ok(found.includes("y"));
        ok(found.includes("id"));
        ok(!found.includes("other"));
    });

    test("defaultSmilesColumn prefers a name containing 'smi'", () => {
        eq(ing.defaultSmilesColumn(columns, ["smiles"]), "smiles");
    });

    test("defaultSmilesColumn takes the LAST 'smi' name, as Python did", () => {
        const cols = ["smiles_a", "x", "smiles_b"];
        eq(ing.defaultSmilesColumn(cols, ["smiles_a", "smiles_b"]), "smiles_b");
    });

    test("defaultSmilesColumn falls back to the sniffed column", () => {
        eq(ing.defaultSmilesColumn(["a", "b"], ["b"]), "b");
    });

    test("defaultTargetColumn takes the last numeric column and skips SMILES", () => {
        eq(ing.defaultTargetColumn(columns, ["id", "y", "flag"], "smiles"), "flag");
    });

    test("defaultTargetColumn never returns the SMILES column", () => {
        eq(ing.defaultTargetColumn(["smiles", "y"], ["smiles", "y"], "smiles"), "y");
    });

    test("defaultTargetColumn returns null when nothing is numeric", () => {
        eq(ing.defaultTargetColumn(["a"], [], "a"), null);
    });

    // ----------------------------------------------------------- task type

    group("task type");

    test("exactly two distinct values means classification", () => {
        eq(ing.detectTaskType(["0", "1", "0", "1"]), "classification");
    });

    test("more than two distinct values means regression", () => {
        eq(ing.detectTaskType(["1.5", "2.5", "3.5"]), "regression");
    });

    test("blanks count as one distinct value, as dropna=False did", () => {
        eq(ing.detectTaskType(["1", ""]), "classification");
        eq(ing.detectTaskType(["1", "", "2"]), "regression");
    });

    // ------------------------------------------------------------ sampling

    group("sampling");

    test("capRows leaves small datasets alone", () => {
        const out = ing.capRows(rows, 10, ing.mulberry32(1));
        eq(out.rows.length, 3);
        eq(out.downsampled, false);
    });

    test("capRows truncates and flags larger datasets", () => {
        const many = Array.from({ length: 50 }, (_, i) => ({ i }));
        const out = ing.capRows(many, 10, ing.mulberry32(1));
        eq(out.rows.length, 10);
        eq(out.downsampled, true);
    });

    test("capRows is deterministic for a given seed", () => {
        const many = Array.from({ length: 50 }, (_, i) => ({ i }));
        const a = ing.capRows(many, 10, ing.mulberry32(7)).rows.map((r) => r.i);
        const b = ing.capRows(many, 10, ing.mulberry32(7)).rows.map((r) => r.i);
        deepEq(a, b);
    });

    // ---------------------------------------------------------- validation

    group("validation");

    test("validateSelection counts usable rows", () => {
        const mixed = [
            { smiles: "CCO", y: "1.0" },
            { smiles: "CCN", y: "not-a-number" },
            { smiles: "hello world", y: "2.0" },
            { smiles: "", y: "3.0" },
        ];
        const v = ing.validateSelection(mixed, "smiles", "y", fakeIsMolecule);
        eq(v.total, 4);
        eq(v.validSmiles, 2, "CCO and CCN parse");
        eq(v.numericTarget, 3);
        eq(v.usable, 1, "only CCO has both");
    });

    test("validateSelection reports the task type of usable targets", () => {
        const binary = [
            { smiles: "CCO", y: "0" },
            { smiles: "CCN", y: "1" },
            { smiles: "CCC", y: "0" },
        ];
        eq(ing.validateSelection(binary, "smiles", "y", fakeIsMolecule).taskType, "classification");
    });

    test("validateSelection flags datasets over the row cap", () => {
        const big = Array.from({ length: ing.MAX_ROWS + 5 }, () => ({ smiles: "CCO", y: "1.0" }));
        const v = ing.validateSelection(big, "smiles", "y", fakeIsMolecule);
        eq(v.willDownsample, true);
        eq(v.maxRows, ing.MAX_ROWS);
    });
})();

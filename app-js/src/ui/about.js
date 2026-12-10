/**
 * In-app About, How-To, Privacy, and Citation modal.
 *
 * Replaces the standalone about.txt / terms_of_use.txt / howto.pdf routes of
 * the legacy Python Tornado app so visitors arriving at WISP-WEB have context,
 * privacy assurance, and paper citations right inside the interface.
 */

import { showOverlayContent } from "./shell.js";

const PAPERS = [
    {
        title: "When machine learning models learn chemistry I: quantifying explainability with matched molecular pairs",
        authors: "Kerrin Janssen, Jan M. Wollschläger, Jonny Proppe, and Andreas H. Göller",
        venue: "Digital Discovery, 2026, 5 (2), 571–582",
        doi: "10.1039/D5DD00398A",
        url: "https://doi.org/10.1039/D5DD00398A",
    },
    {
        title: "When machine learning models learn chemistry II: applying WISP to real-world examples",
        authors: "Kerrin Janssen, Jan M. Wollschläger, Jonny Proppe, and Andreas H. Göller",
        venue: "Digital Discovery, 2026, 5 (2), 583–591",
        doi: "10.1039/D5DD00399G",
        url: "https://doi.org/10.1039/D5DD00399G",
    },
];

const BIBTEX = `@article{janssen2026wisp1,
  title   = {When machine learning models learn chemistry I: quantifying explainability with matched molecular pairs},
  author  = {Janssen, Kerrin and Wollschl{\\"a}ger, Jan M. and Proppe, Jonny and G{\\"o}ller, Andreas H.},
  journal = {Digital Discovery},
  year    = {2026},
  volume  = {5},
  number  = {2},
  pages   = {571--582},
  doi     = {10.1039/D5DD00398A}
}

@article{janssen2026wisp2,
  title   = {When machine learning models learn chemistry II: applying WISP to real-world examples},
  author  = {Janssen, Kerrin and Wollschl{\\"a}ger, Jan M. and Proppe, Jonny and G{\\"o}ller, Andreas H.},
  journal = {Digital Discovery},
  year    = {2026},
  volume  = {5},
  number  = {2},
  pages   = {583--591},
  doi     = {10.1039/D5DD00399G}
}`;

/** @param {string} text */
function sectionHeading(text) {
    const h = document.createElement("h3");
    h.className = "about-heading";
    h.textContent = text;
    return h;
}

/** @param {string} text */
function para(text) {
    const p = document.createElement("p");
    p.className = "about-text";
    p.textContent = text;
    return p;
}

/** @param {string} href @param {string} label */
function extLink(href, label) {
    const a = document.createElement("a");
    a.href = href;
    a.target = "_blank";
    a.rel = "noopener noreferrer";
    a.textContent = label;
    return a;
}

export function showAboutModal() {
    const frag = document.createDocumentFragment();

    frag.appendChild(
        para(
            "WISP (Workflow for Interpretability Scoring using matched molecular Pairs) " +
                "quantitatively evaluates how faithfully atom-level explainability methods " +
                "capture structure–property relationships learned by machine learning models."
        )
    );

    frag.appendChild(sectionHeading("Quick start"));
    const steps = document.createElement("ol");
    steps.className = "about-list";
    for (const step of [
        "Load a CSV, TSV, or SDF dataset from the sidebar (or pick a bundled example on the Dataset tab) and verify the detected SMILES and target columns.",
        "Click Submit to standardize molecules, train candidate models, compute feature importance, and index matched molecular pairs (MMPs).",
        "Inspect model performance, MMP rules, per-molecule Atom Contributions, and run the WISP Δ-attribution analysis to check whether explanations track model predictions and experiment.",
    ]) {
        const li = document.createElement("li");
        li.textContent = step;
        steps.appendChild(li);
    }
    frag.appendChild(steps);

    frag.appendChild(sectionHeading("Privacy & local execution"));
    frag.appendChild(
        para(
            "WISP-WEB runs 100% locally in your browser using WebAssembly (RDKit.js) and Web Workers. " +
                "No structures, targets, or models are uploaded to any server; jobs are cached only in your " +
                "browser's IndexedDB."
        )
    );

    frag.appendChild(sectionHeading("Publications & citation"));
    const list = document.createElement("ul");
    list.className = "about-list";
    for (const paper of PAPERS) {
        const li = document.createElement("li");
        const title = document.createElement("strong");
        title.textContent = paper.title;
        li.appendChild(title);
        li.appendChild(document.createElement("br"));
        li.appendChild(document.createTextNode(`${paper.authors}. ${paper.venue}. `));
        li.appendChild(extLink(paper.url, `doi:${paper.doi}`));
        list.appendChild(li);
    }
    frag.appendChild(list);

    const pre = document.createElement("pre");
    pre.className = "about-bib";
    pre.textContent = BIBTEX;
    frag.appendChild(pre);

    const copyBtn = document.createElement("button");
    copyBtn.type = "button";
    copyBtn.className = "nav-button";
    copyBtn.textContent = "Copy BibTeX";
    copyBtn.addEventListener("click", () => {
        if (navigator.clipboard && navigator.clipboard.writeText) {
            navigator.clipboard.writeText(BIBTEX).then(() => {
                copyBtn.textContent = "Copied!";
                setTimeout(() => {
                    copyBtn.textContent = "Copy BibTeX";
                }, 1500);
            });
        }
    });
    frag.appendChild(copyBtn);

    frag.appendChild(sectionHeading("Source & licences"));
    const foot = document.createElement("p");
    foot.className = "about-text";
    foot.appendChild(document.createTextNode("Source code: "));
    foot.appendChild(extLink("https://github.com/jmwoll/ml-XAI", "github.com/jmwoll/ml-XAI"));
    foot.appendChild(
        document.createTextNode(
            " (MIT License) · Contact: TU Braunschweig, Institute of Physical and Theoretical Chemistry (molecularxai-lab@tu-braunschweig.de). " +
                "Vendored libraries: RDKit.js (BSD-3-Clause), D3 (ISC), InChI (MIT)."
        )
    );
    frag.appendChild(foot);

    showOverlayContent("About WISP-WEB", frag);
}

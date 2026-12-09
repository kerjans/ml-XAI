/**
 * App shell: collapsible sidebar, tab switching, and the log overlay.
 *
 * In the Python app the tab -> container mapping was duplicated between
 * site.html and ui.js, which made it easy to break. Here the mapping lives in
 * the markup (`data-panel` on each tab button) and nowhere else.
 */

/** @type {Array<(panelId: string) => void>} */
const tabListeners = [];

export function initShell() {
    initSidebar();
    initTabs();
    initOverlay();
}

function initSidebar() {
    const ext = document.getElementById("left-column-ext");
    const min = document.getElementById("left-column-min");
    if (!ext || !min) return;

    const collapsed = localStorage.getItem("wisp.sidebar") === "collapsed";
    apply(collapsed);

    for (const btn of document.querySelectorAll(".collapsible")) {
        btn.addEventListener("click", () => {
            const nowCollapsed = ext.style.display !== "none";
            apply(nowCollapsed);
            localStorage.setItem("wisp.sidebar", nowCollapsed ? "collapsed" : "expanded");
        });
    }

    /** @param {boolean} isCollapsed */
    function apply(isCollapsed) {
        ext.style.display = isCollapsed ? "none" : "flex";
        min.style.display = isCollapsed ? "flex" : "none";
    }
}

function initTabs() {
    const buttons = Array.from(document.querySelectorAll(".collapsiblex"));
    if (!buttons.length) return;

    for (const btn of buttons) {
        btn.addEventListener("click", () => {
            const panelId = btn.getAttribute("data-panel");
            if (!panelId) return;

            buttons.forEach((b) => b.classList.remove("collapsiblex-active"));
            btn.classList.add("collapsiblex-active");

            for (const panel of document.querySelectorAll(".panel")) {
                panel.classList.toggle("active", panel.id === panelId);
            }
            tabListeners.forEach((fn) => fn(panelId));
        });
    }

    /** @type {HTMLElement} */ (buttons[0]).click();
}

/**
 * Called whenever a tab becomes visible. The heatmap gallery uses this to
 * render lazily, as the Python UI did via its "Atom Contributions" hook.
 * @param {(panelId: string) => void} fn
 */
export function onTabShown(fn) {
    tabListeners.push(fn);
}

/** @param {string} panelId */
export function showTab(panelId) {
    const btn = document.querySelector(`.collapsiblex[data-panel="${panelId}"]`);
    if (btn) /** @type {HTMLElement} */ (btn).click();
}

function initOverlay() {
    const overlay = document.getElementById("overlay");
    if (!overlay) return;
    overlay.addEventListener("click", (ev) => {
        if (ev.target === overlay) closeOverlay();
    });
    document.addEventListener("keydown", (ev) => {
        if (ev.key === "Escape") closeOverlay();
    });
}

export function closeOverlay() {
    const overlay = document.getElementById("overlay");
    const body = document.getElementById("overlayText");
    if (overlay) overlay.classList.remove("open");
    if (body) body.textContent = "";
}

/**
 * Show text in the modal overlay (job logs).
 * @param {string} title
 * @param {string} text
 */
export function showOverlay(title, text) {
    const pre = document.createElement("pre");
    pre.textContent = text && text.length ? text : "(empty)";
    showOverlayContent(title, pre);
}

/**
 * Show arbitrary DOM content in the modal overlay.
 * @param {string} title
 * @param {Node} content
 */
export function showOverlayContent(title, content) {
    const overlay = document.getElementById("overlay");
    const body = document.getElementById("overlayText");
    if (!overlay || !body) return;

    body.textContent = "";

    const heading = document.createElement("p");
    heading.className = "panel-title";
    heading.textContent = title;
    body.appendChild(heading);

    body.appendChild(content);

    const close = document.createElement("button");
    close.className = "closeButton";
    close.textContent = "close";
    close.addEventListener("click", closeOverlay);
    body.appendChild(close);

    overlay.classList.add("open");
}

/**
 * @param {string} id
 * @returns {HTMLElement}
 */
export function el(id) {
    const node = document.getElementById(id);
    if (!node) throw new Error(`missing element #${id}`);
    return node;
}

/** Replace a panel's contents with a short italic placeholder. */
export function placeholder(panelId, message) {
    const panel = document.getElementById(panelId);
    if (!panel) return;
    panel.textContent = "";
    const p = document.createElement("p");
    p.className = "placeholder";
    p.textContent = message;
    panel.appendChild(p);
}

/** A highlighted note banner. */
export function noteBanner(text) {
    const div = document.createElement("div");
    div.className = "note-banner";
    div.textContent = text;
    return div;
}


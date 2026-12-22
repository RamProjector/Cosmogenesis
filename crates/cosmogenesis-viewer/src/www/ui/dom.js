/** Shared DOM access and safe text construction helpers for the workbench. */
export const $ = (id) => document.getElementById(id);

export function esc(value) {
  return String(value == null ? "" : value).replace(/[&<>"']/g,
    (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
}

export function el(tag, cls, text) {
  const node = document.createElement(tag);
  if (cls) node.className = cls;
  if (text != null) node.textContent = String(text);
  return node;
}

export function kvRow(parent, key, value) {
  parent.appendChild(el("div", "k", key));
  parent.appendChild(el("div", "v", value));
}

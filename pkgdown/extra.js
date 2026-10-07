// Generated using AI (Claude). Not yet reviewed by a human.
//
// Draw ```mermaid blocks, which GitHub renders natively but pkgdown leaves as
// <pre class="mermaid"><code>. Mermaid is fetched only on pages that have one.
document.addEventListener("DOMContentLoaded", async () => {
  const blocks = document.querySelectorAll("pre.mermaid");
  if (!blocks.length) return;
  blocks.forEach((pre) => {
    const div = document.createElement("div");
    div.className = "mermaid";
    div.textContent = pre.textContent;
    pre.replaceWith(div);
  });
  const { default: mermaid } = await import(
    "https://cdn.jsdelivr.net/npm/mermaid@11/dist/mermaid.esm.min.mjs"
  );
  mermaid.initialize({ startOnLoad: false, theme: "neutral" });
  await mermaid.run({ querySelector: "div.mermaid" });
});

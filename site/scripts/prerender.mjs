/** Writes every page of the built site as its own HTML file, its picture, and a list of them all. */

import { execFileSync } from "node:child_process"
import { mkdirSync, readFileSync, rmSync, writeFileSync } from "node:fs"
import { dirname, resolve } from "node:path"

import { card, HEIGHT, WIDTH } from "./card.mjs"

const root = resolve(import.meta.dirname, "..")
const dist = resolve(root, "dist")
const { homepage } = JSON.parse(
  readFileSync(resolve(root, "package.json"), "utf8")
)
const site = homepage.replace(/\/$/, "")

const { pages, moved } = await import(resolve(root, "dist-ssr/entry-server.js"))
const template = readFileSync(resolve(dist, "index.html"), "utf8")

const escape = (text) =>
  text
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll('"', "&quot;")

/** Replace text that must be there exactly once. */
function fill(html, from, to) {
  if (html.split(from).length !== 2)
    throw new Error(`index.html must hold '${from}' once`)
  return html.replace(from, () => to)
}

function write(path, content) {
  const file = resolve(dist, `.${path}`)
  mkdirSync(dirname(file), { recursive: true })
  writeFileSync(file, content)
}

/** Shorten a description to what search engines and chat programs show, at the end of a word. */
function short(text) {
  if (text.length <= 200) return text
  return `${text.slice(0, 199).replace(/[\s,;:.(]+\S*$/, "")}…`
}

/** What the page says about itself to search engines, and to programs that show links. */
function head({ path, title, name, about, card }) {
  const picture = `${site}${pictureOf(path)}`
  const property = (key, content) =>
    `<meta property="${key}" content="${escape(content)}" />`
  const named = (key, content) =>
    `<meta name="${key}" content="${escape(content)}" />`
  return [
    `<title>${escape(title)}</title>`,
    named("description", short(about)),
    `<link rel="canonical" href="${site}${path}" />`,
    property("og:type", path === "/" ? "website" : "article"),
    property("og:site_name", "Totum"),
    property("og:title", name),
    property("og:description", short(about)),
    property("og:url", `${site}${path}`),
    property("og:image", picture),
    property("og:image:type", "image/jpeg"),
    property("og:image:width", String(WIDTH)),
    property("og:image:height", String(HEIGHT)),
    property("og:image:alt", `Totum: ${card.heading}`),
    named("twitter:card", "summary_large_image"),
    named("twitter:title", name),
    named("twitter:description", short(about)),
    named("twitter:image", picture),
    named("twitter:image:alt", `Totum: ${card.heading}`),
  ].join("\n    ")
}

const pictureOf = (path) =>
  `/cards/${path === "/" ? "home" : path.slice(1, -1)}.jpg`

const listed = pages.filter(({ path }) => path.endsWith("/"))
for (const page of listed) {
  if (!page.about) throw new Error(`${page.path} has no description`)
  let html = fill(template, "<!--HEAD-->", head(page))
  html = fill(
    html,
    '<div id="root"></div>',
    `<div id="root">${await page.render()}</div>`
  )
  write(`${page.path}index.html`, html)
  write(pictureOf(page.path), await card(page.card))
}

// GitHub Pages shows this for every address that does not exist, so it must not be listed.
for (const { path, title, render } of pages.filter(
  (page) => !listed.includes(page)
)) {
  const html = fill(
    template,
    "<!--HEAD-->",
    `<title>${escape(title)}</title>\n    <meta name="robots" content="noindex" />`
  )
  write(
    path,
    fill(
      html,
      '<div id="root"></div>',
      `<div id="root">${await render()}</div>`
    )
  )
}

// A page that moved leaves a note at its old address that sends the reader on, with the part of
// the page they asked for. It is not listed, so search engines keep only the new address.
for (const { from, to } of moved) {
  const there = `${site}${to}`
  write(
    `${from}index.html`,
    `<!doctype html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <title>Moved to ${escape(there)}</title>
    <meta name="robots" content="noindex" />
    <link rel="canonical" href="${escape(there)}" />
    <meta http-equiv="refresh" content="0; url=${escape(there)}" />
    <script>location.replace(${JSON.stringify(there)} + location.hash)</script>
  </head>
  <body><p>This page is now at <a href="${escape(there)}">${escape(there)}</a>.</p></body>
</html>
`
  )
}

// The guides for agents are made from the documents by `scripts/llms.py`, and the site serves them
// at its root. The short one is checked in, and a test keeps it current. The full one lists every
// library program, so it is made now, from this checkout, and never goes old.
write("/llms.txt", readFileSync(resolve(root, "../llms.txt"), "utf8"))
write(
  "/llms-full.txt",
  execFileSync("python3", [resolve(root, "scripts/llms.py"), "full"], {
    encoding: "utf8",
    maxBuffer: 1 << 28,
  })
)

write("/sitemap.txt", listed.map(({ path }) => `${site}${path}\n`).join(""))
rmSync(resolve(root, "dist-ssr"), { recursive: true })
console.log(
  `wrote ${pages.length} pages, ${listed.length} cards, and ${moved.length} notes for moved pages`
)

/** Makes the rest of the repository part of the site: its documents, its programs, and its checker. */

import { execFileSync } from "node:child_process"
import {
  createReadStream,
  existsSync,
  readdirSync,
  readFileSync,
} from "node:fs"
import { basename, resolve } from "node:path"
import type { Plugin } from "vite"

import { claims, docstring, uses } from "../src/lib/claims.ts"
import { frontOf } from "../src/lib/markdown.ts"

export const repository = resolve(import.meta.dirname, "../..")
const pyodide = resolve(import.meta.dirname, "../node_modules/pyodide")

const SUFFIX = ".totum.py"
const PYODIDE_FILES = [
  "pyodide.mjs",
  "pyodide.asm.mjs",
  "pyodide.asm.wasm",
  "python_stdlib.zip",
  "pyodide-lock.json",
]
const TYPES: Record<string, string> = {
  mjs: "text/javascript",
  wasm: "application/wasm",
  zip: "application/zip",
  json: "application/json",
}

function read(path: string): string {
  return readFileSync(resolve(repository, path), "utf8")
}

/** Every file under a folder that ends in `suffix`, as paths from the repository root. */
function files(folder: string, suffix: string): string[] {
  return readdirSync(resolve(repository, folder), {
    recursive: true,
    encoding: "utf8",
  })
    .filter((name) => name.endsWith(suffix))
    .map((name) => `${folder}/${name.replaceAll("\\", "/")}`)
    .sort()
}

function documentPath(file: string): string {
  const fixed: Record<string, string> = {
    "docs/learn.md": "/learn/",
    "docs/prove.md": "/prove/",
    "docs/specs/language.md": "/reference/",
    "docs/specs/values.md": "/values/",
    "docs/specs/command.md": "/command/",
    "docs/specs/ranges.md": "/ranges/",
    "docs/specs/mechanisms.md": "/mechanisms/",
    "docs/specs/records.md": "/records/",
    "docs/specs/sorry.md": "/unfinished/",
    "docs/specs/every-case.md": "/every-case/",
    "docs/specs/cases.md": "/cases/",
    "docs/specs/certificates.md": "/certificates/",
    "docs/specs/discovery.md": "/discovery/",
    "docs/specs/orbits.md": "/orbits/",
    "ROADMAP.md": "/roadmap/",
    "CONTRIBUTING.md": "/contributing/",
  }
  // A part of a page that was split lives under that page: docs/specs/language/limits.md is
  // /reference/limits/, after docs/specs/language.md at /reference/.
  const part = /^(docs\/specs\/[\w-]+)\/([\w-]+)\.md$/.exec(file)
  if (part && existsSync(resolve(repository, `${part[1]}.md`)))
    return `${documentPath(`${part[1]}.md`)}${part[2]}/`
  return (
    fixed[file] ??
    `/${file
      .replace("docs/adr/", "decisions/")
      .replace("docs/", "")
      .replace(/(README)?\.md$/, "/")
      .replace("//", "/")}`
  )
}

/** The first plain paragraph of a document, which search engines show. */
function summary(source: string): string {
  const paragraph = source
    .split(/\n{2,}/)
    .find((part) => /^[A-Z`*[]/.test(part) && !part.startsWith("**Status"))
  return (paragraph ?? "")
    .replace(/\[([^\]]*)\]\([^)]*\)/g, "$1")
    .replace(/[`*]/g, "")
    .replace(/\s+/g, " ")
    .trim()
}

/**
 * Every page of the specifications, in their folder and the folders under it, so that a new page or
 * a page split into parts is on the site without being listed here. The folder's README only says
 * how to write one, and the map of the world is the library's own page.
 */
function specifications(): string[] {
  return files("docs/specs", ".md").filter(
    (file) => !["docs/specs/README.md", "docs/specs/world.md"].includes(file)
  )
}

/**
 * The parts of a page that was split, in the order its own text first links to them, then any it
 * does not link to by name.
 */
function partsOf(file: string): string[] {
  const folder = file.replace(/\.md$/, "")
  if (!existsSync(resolve(repository, folder))) return []
  const text = read(file)
  const place = (part: string) => {
    const at = text.indexOf(`${part.slice(folder.length + 1)}`)
    return at < 0 ? Infinity : at
  }
  return files(folder, ".md").sort(
    (a, b) => place(a) - place(b) || a.localeCompare(b)
  )
}

function documents() {
  return [
    "docs/learn.md",
    "docs/prove.md",
    ...specifications(),
    "ROADMAP.md",
    "CONTRIBUTING.md",
    ...files("docs/research", ".md"),
    ...files("docs/adr", ".md"),
  ].map((file) => {
    const { description, body } = frontOf(read(file))
    const title = /^# (.+)$/m.exec(body)?.[1]
    if (!title) throw new Error(`${file} has no title`)
    return {
      file,
      path: documentPath(file),
      parts: partsOf(file).map(documentPath),
      title,
      description,
      about: description ?? summary(body),
    }
  })
}

/** The names of the experiments as the map writes them, such as "Michelson Morley". */
function experimentTitles(): Map<string, string> {
  const section = read("docs/specs/world.md")
    .split("\n## Experiments\n")[1]
    .split("\n## ")[0]
  return new Map(
    [...section.matchAll(/^\| (\w[^|]*) \| `/gm)].map(([, title]) => [
      title.toLowerCase().replace(/\W/g, "_"),
      title,
    ])
  )
}

function programs(folder: string) {
  const titles = experimentTitles()
  return files(folder, SUFFIX).map((file) => {
    const name = basename(file, SUFFIX)
    const title = titles.get(name) ?? name.replaceAll("_", " ")
    return {
      file,
      name,
      title: title[0].toUpperCase() + title.slice(1),
      about: docstring(read(file)).split("\n\n")[0].replace(/\s+/g, " "),
    }
  })
}

function headings(source: string): string[] {
  return [
    ...source.replace(/^```[\s\S]*?^```/gm, "").matchAll(/^#{2,3} (.+)$/gm),
  ].map((match) => match[1])
}

/** The names in a Python file's `__all__`, as written between its brackets. */
function exported(path: string): string[] {
  const list = /^__all__ = \[([\s\S]*?)\]/m.exec(read(path))
  if (!list) throw new Error(`${path} has no __all__`)
  return [...list[1].matchAll(/"(\w+)"/g)].map((match) => match[1])
}

const MODULES: Record<string, () => unknown> = {
  /** The names that `from totum import *` gives a program, for highlighting them. */
  "virtual:vocabulary": () => ({
    words: exported("src/totum/__init__.py"),
    elements: exported("src/totum/chemistry/atoms.py"),
    molecules: exported("src/totum/chemistry/molecules.py"),
  }),
  /** What exists, and where. Small, as every page loads it. */
  "virtual:repository": () => ({
    documents: documents(),
    library: programs("src/lib"),
    examples: programs("examples"),
  }),
  /** What every program claims and every document discusses. Loaded when needed. */
  "virtual:law-graph": () =>
    JSON.parse(
      execFileSync(
        "python3",
        [resolve(repository, "site/scripts/law_graph.py")],
        { encoding: "utf8" }
      )
    ),
  "virtual:claims": () => ({
    programs: Object.fromEntries(
      [...files("src/lib", SUFFIX), ...files("examples", SUFFIX)].map(
        (file) => {
          const source = read(file)
          return [file, { uses: uses(source), claims: claims(source) }]
        }
      )
    ),
    headings: Object.fromEntries(
      documents().map(({ file }) => [file, headings(read(file))])
    ),
  }),
}

/** The checker and the library, as the browser's Python will find them. */
function checker(): string {
  // Text files that an example reads, such as a made-up genome, go too, so it runs on the site.
  const sources = [
    ...files("src/totum", ".py"),
    ...files("src/lib", SUFFIX),
    ...files("src/lib", ".csv"),
    ...files("examples", ".txt"),
  ]
  return JSON.stringify(
    Object.fromEntries(sources.map((file) => [file, read(file)]))
  )
}

/** The language reference, the world map, and the examples as one plain-text file. */
function llms(): string {
  const reference = frontOf(read("docs/specs/language.md")).body
  const world = read("docs/specs/world.md")
  const start = reference.indexOf("## Programs")
  if (start < 0) throw new Error("language.md has no '## Programs' heading")
  const map = world.indexOf("## How to read it")
  if (map < 0) throw new Error("world.md has no '## How to read it' heading")
  return [
    "# Totum\n",
    "> A simple programming language to understand our entire world, with the laws of nature built in.\n",
    "Programs are Python files.\n",
    "Check a program with this command:\n",
    "```sh\nuvx totum file.totum.py\n```\n",
    reference.slice(start),
    "# The library\n",
    world.slice(map),
    ...specifications()
      .filter((file) => file !== "docs/specs/language.md")
      .map((file) => frontOf(read(file)).body),
    "## Examples\n",
    ...files("examples", SUFFIX).map(
      (file) =>
        `### ${file.replace("examples/", "")}\n\n\`\`\`python\n${read(file).trim()}\n\`\`\`\n`
    ),
  ].join("\n")
}

/** Files that the site serves as they are, besides its own pages. */
const GENERATED: Record<string, () => string> = {
  "llms.txt": llms,
  "totum.json": checker,
}

export function repositoryPlugin(): Plugin {
  let ssr = false
  return {
    name: "repository",
    configResolved(config) {
      ssr = Boolean(config.build.ssr)
    },
    resolveId(id) {
      return id in MODULES ? `\0${id}` : undefined
    },
    load(id) {
      const make = id.startsWith("\0") && MODULES[id.slice(1)]
      return make ? `export default ${JSON.stringify(make())}` : undefined
    },
    generateBundle() {
      if (ssr) return
      for (const [fileName, make] of Object.entries(GENERATED))
        this.emitFile({ type: "asset", fileName, source: make() })
      for (const name of PYODIDE_FILES)
        this.emitFile({
          type: "asset",
          fileName: `pyodide/${name}`,
          source: readFileSync(resolve(pyodide, name)),
        })
    },
    configureServer(server) {
      server.middlewares.use((request, response, next) => {
        const path = request.url?.split("?")[0].replace(server.config.base, "")
        if (path && path in GENERATED) {
          response.setHeader("Content-Type", "text/plain; charset=utf-8")
          response.end(GENERATED[path]())
        } else if (path && PYODIDE_FILES.includes(basename(path))) {
          const type = TYPES[path.split(".").at(-1)!]
          response.setHeader("Content-Type", type)
          createReadStream(resolve(pyodide, basename(path))).pipe(response)
        } else next()
      })
    },
  }
}

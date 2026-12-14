import repository from "virtual:repository"

export const GITHUB = "https://github.com/tinyhumansai/chemlean"
export const FORUM = `${GITHUB}/discussions`
export const PYPI = "https://pypi.org/project/chemlean/"
export const DISCORD = "https://discord.tinyhumans.ai/"

/** The address of a page or file of this site. */
export function to(path: string): string {
  return import.meta.env.BASE_URL + path.replace(/^\//, "")
}

export type NavItem = { title: string; href: string }

const page = (title: string, path: string): NavItem => ({
  title,
  href: to(path),
})

export const SECTIONS: { title: string; items: NavItem[] }[] = [
  {
    title: "Start here",
    items: [
      page("Learn Chemlean", "/learn/"),
      page("Playground", "/play/"),
      page("Use it with an agent", "/agents/"),
    ],
  },
  {
    title: "Documentation",
    items: [
      page("Language reference", "/reference/"),
      page("Values", "/values/"),
      page("The command", "/command/"),
      page("Shortcuts and ranges", "/ranges/"),
      page("Kinds of reactions", "/mechanisms/"),
      page("Records of a search", "/records/"),
      page("Unfinished proofs", "/unfinished/"),
      page("Proofs for every case", "/every-case/"),
      page("Taking cases", "/cases/"),
      page("Proofs that others can check", "/certificates/"),
      page("Finding what lasts", "/discovery/"),
      page("Following motions", "/orbits/"),
      page("Library", "/library/"),
      page("Experiments", "/experiments/"),
    ],
  },
  {
    title: "Why it is this way",
    items: [
      page("Executable science", "/research/narrative/"),
      page("Research", "/research/"),
      page("Decisions", "/decisions/"),
    ],
  },
  {
    title: "Community",
    items: [
      { title: "Forum", href: FORUM },
      { title: "Discord", href: DISCORD },
      { title: "GitHub", href: GITHUB },
      page("Get involved", "/community/"),
      page("Contributing", "/contributing/"),
      page("Roadmap", "/roadmap/"),
    ],
  },
]

/** The page for a file of the repository, or where GitHub shows it. */
export function addressOf(file: string): string {
  const document = repository.documents.find((d) => d.file === file)
  if (document) return to(document.path)
  if (file === "docs/specs/world.md") return to("/library/")
  if (file === "docs/adr") return to("/decisions/")
  const program = /^(src\/lib|examples).*\/(\w+)\.chem\.py$/.exec(file)
  if (program) {
    const [, folder, name] = program
    if (folder === "src/lib") return to(`/library/${name}/`)
    if (file.startsWith("examples/experiments/"))
      return to(`/experiments/${name}/`)
    return to(`/play/?program=${name}`)
  }
  return `${GITHUB}/blob/main/${file}`
}

/** Where a link written in a document of the repository leads. */
export function resolveLink(href: string, from: string): string {
  const blob = `${GITHUB}/blob/main/`
  if (href.startsWith("#")) return href
  if (/^[a-z]+:/.test(href) && !href.startsWith(blob)) return href
  const base = new URL(href.startsWith(blob) ? "/" : `/${from}`, "file://")
  const target = new URL(
    href.startsWith(blob) ? href.slice(blob.length) : href,
    base
  )
  return (
    addressOf(decodeURI(target.pathname).replace(/^\/|\/$/g, "")) + target.hash
  )
}

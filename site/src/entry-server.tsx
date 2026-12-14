/** Draws each page as HTML when the site is built, for readers and agents without JavaScript. */

import { StrictMode } from "react"
import { renderToString } from "react-dom/server"
import repository from "virtual:repository"

import { App, show } from "@/app"
import { to } from "@/lib/site"
import { experiments } from "@/lib/world"
import { missing, pageTitle, type Route, routes } from "@/routes"

type Art = "molecules" | "cloud" | "orbit"

const ART: Record<string, Art> = {
  particles: "cloud",
  quantum: "cloud",
  information: "cloud",
  nuclei: "cloud",
  atoms: "cloud",
  motion: "orbit",
  astronomy: "orbit",
  cosmos: "orbit",
}

/** The folder of the library that a program is in, or that an experiment mostly rests on. */
function layerOf(path: string): string | undefined {
  const [, section, name] = path.split("/")
  const wanted = section === "experiments" ? experiments.get(name) : [name]
  const folders = (wanted ?? []).map(
    (program) =>
      repository.library
        .find((known) => known.name === program)
        ?.file.split("/")[2]
  )
  return folders.find((folder) => folder && folder in ART)
}

const SECTIONS: Record<string, string> = {
  library: "Library",
  experiments: "Experiments",
  research: "Research",
  decisions: "Decisions",
}

/** The description without what a link already shows, or what only leads to a list. */
function aboutOf({ title, about }: Route) {
  const rest = about.startsWith(`${title}. `)
    ? about.slice(title.length + 2)
    : about
  return rest.replace(/(?<=[.?!]) [^.?!]*:$/, "")
}

/** What the picture for a shared link shows. */
function cardOf(route: Route) {
  const { path, title } = route
  const [, section, name] = path.split("/")
  return {
    heading:
      path === "/"
        ? "A formal programming language to understand our entire world"
        : title,
    about:
      path === "/"
        ? "The laws of nature are built in. Write down what you believe about the world, and Totum checks whether it holds."
        : aboutOf(route),
    section: name ? SECTIONS[section] : undefined,
    art: ART[layerOf(path) ?? ""] ?? "molecules",
  }
}

export const pages = [...routes, missing].map((route) => ({
  path: route.path,
  title: pageTitle(route),
  name: route.title,
  about: aboutOf(route),
  card: cardOf(route),
  render: async () =>
    renderToString(
      <StrictMode>
        <App first={await show(to(route.path))} />
      </StrictMode>
    ),
}))

/**
 * Where the parts of a split page used to be. They first went out under the folder they are in,
 * such as /specs/language/limits/, and now live under the page they belong to, such as
 * /reference/limits/, so a link that was shared keeps working.
 */
export const moved = repository.documents
  .filter(({ file }) => /^docs\/specs\/[\w-]+\/[\w-]+\.md$/.test(file))
  .map(({ file, path }) => ({
    from: `/${file.replace(/^docs\//, "").replace(/\.md$/, "/")}`,
    to: path,
  }))
  .filter(({ from, to }) => from !== to && !routes.some((r) => r.path === from))

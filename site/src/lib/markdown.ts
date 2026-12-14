/** The text of a heading, without its Markdown. */
export function headingText(markdown: string): string {
  return markdown.replace(/\[([^\]]*)\]\([^)]*\)/g, "$1").replace(/[`*]/g, "")
}

/** The anchor GitHub gives a heading, so that links between documents keep working. */
export function slug(text: string): string {
  return text
    .toLowerCase()
    .replace(/[^\p{L}\p{N}_\- ]/gu, "")
    .replaceAll(" ", "-")
}

export type Heading = { title: string; id: string; level: number }

/**
 * A document split into what it says about itself and its text. What it says about itself is a
 * block of `name: value` lines between two lines of `---` at its very top, as GitBook and GitHub
 * read them. Only `description` is used: one sentence on what the page is for, which the page
 * shows under its title and search engines show under its link.
 */
export function frontOf(source: string): {
  description?: string
  body: string
} {
  const block = /^---\n([\s\S]*?)\n---\n+/.exec(source)
  if (!block) return { body: source }
  const fields = new Map(
    block[1]
      .split("\n")
      .map((line) => /^(\w+):\s*(.*)$/.exec(line))
      .filter((field) => field !== null)
      .map(([, name, value]) => [name, value.replace(/^(["'])(.*)\1$/, "$2")])
  )
  return {
    description: fields.get("description"),
    body: source.slice(block[0].length),
  }
}

export function headings(source: string): Heading[] {
  const prose = source.replace(/^```[\s\S]*?^```/gm, "")
  return [...prose.matchAll(/^(#{2,3}) (.+)$/gm)].map((match) => {
    const title = headingText(match[2])
    return { title, id: slug(title), level: match[1].length }
  })
}

/**
 * A program that can be checked as it stands, rather than a fragment of one. Its block says so
 * with the word `totum` after the language: a fence of three backticks, then `python totum`.
 */
export function isProgram(meta: string | undefined): boolean {
  return (meta ?? "").split(/\s+/).includes("totum")
}

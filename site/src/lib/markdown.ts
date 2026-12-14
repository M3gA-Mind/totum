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

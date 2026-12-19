/** Reads what a program claims from its source. Formatting is fixed by ruff, so this can be simple. */

export type Claim = {
  kind: "law" | "theorem" | "reduction" | "rule" | "question"
  name: string
  declaresErrorProof: boolean
  parameters: string
  about: string
  line: number
}

const MARKED =
  /^@(law|theorem|reduction|rule|question)\b(?:\([\s\S]*?\))?\ndef (\w+)\(([\s\S]*?)\):\n(?: {4}"""([\s\S]*?)""")?/gm

/** The text of a docstring, without the indentation of its later lines. */
function undent(text: string): string {
  return text.replace(/\n {4}/g, "\n").trim()
}

export function claims(source: string): Claim[] {
  const found = [...source.matchAll(MARKED)].map((match) => ({
    kind: match[1] as Claim["kind"],
    name: match[2],
    declaresErrorProof: match[1] === "reduction" && /\bproof=/.test(match[0].split("\ndef ")[0]),
    parameters: match[3].replace(/\s+/g, " ").trim().replace(/,$/, ""),
    about: undent(match[4] ?? ""),
    line:
      source.slice(0, match.index).split("\n").length +
      match[0].split("\ndef ")[0].split("\n").length,
  }))
  const marks =
    source.match(/^@(law|theorem|reduction|rule|question)\b/gm)?.length ?? 0
  if (found.length !== marks)
    throw new Error(`read ${found.length} claims of ${marks}`)
  return found
}

/** What the docstring at the top of a program says. */
export function docstring(source: string): string {
  return /^"""([\s\S]*?)"""/.exec(source)?.[1].trim() ?? ""
}

/** The library programs that a program brings in with `use`. */
export function uses(source: string): string[] {
  const names = [...source.matchAll(/\buse\("(\w+)"\)/g)].map((m) => m[1])
  return [...new Set(names)].sort()
}

/** A theorem's name as the sentence it is: digits joined by `_` are a decimal. */
export function sentence(name: string): string {
  return name
    .replace(/(\d)_(?=\d)/g, "$1.")
    .replace(/(\de)_(?=\d)/g, "$1-")
    .replaceAll("_", " ")
}

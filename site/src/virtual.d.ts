declare module "virtual:repository" {
  type Program = { file: string; name: string; title: string; about: string }
  const repository: {
    documents: {
      file: string
      path: string
      /** The addresses of the pages it was split into, in the order it lists them. */
      parts: string[]
      title: string
      /** What the page is for, in one sentence, if it says so at its top. */
      description?: string
      about: string
    }[]
    library: Program[]
    examples: Program[]
  }
  export default repository
}

declare module "virtual:claims" {
  import type { Claim } from "@/lib/claims"
  const index: {
    /** By path in the repository. */
    programs: Record<string, { uses: string[]; claims: Claim[] }>
    headings: Record<string, string[]>
  }
  export default index
}

declare module "virtual:vocabulary" {
  /** What `from totum import *` gives a program, from the `__all__` of each module. */
  const vocabulary: { words: string[]; elements: string[]; molecules: string[] }
  export default vocabulary
}

declare module "virtual:law-graph" {
  export type Standing = "unclassified" | "core" | "empirical" | "derived"
  const graph: Record<
    string,
    { standing: Standing; source: string; uses: string[] }
  >
  export default graph
}

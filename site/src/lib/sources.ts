/** The text of the repository's documents and programs, each downloaded when it is needed. */

const loaders = import.meta.glob<string>(
  [
    "../../../docs/**/*.md",
    "../../../ROADMAP.md",
    "../../../CONTRIBUTING.md",
    "../../../examples/**/*.totum.py",
    "../../../src/lib/**/*.totum.py",
  ],
  { query: "?raw", import: "default" }
)

/** The text of a file, by its path in the repository. */
export function sourceOf(file: string): Promise<string> {
  const load = loaders[`../../../${file}`]
  if (!load) throw new Error(`${file} is not part of the site`)
  return load()
}

import { useEffect, useRef, useState } from "react"
import repository from "virtual:repository"

import { Workbench } from "@/components/workbench"
import { copyText } from "@/lib/copy"
import { sourceOf } from "@/lib/sources"
import { decode, encode } from "@/lib/share"

const FIRST = `# Hydrogen burns in oxygen to make water.
burn = reaction(2 * hydrogen + oxygen >> 2 * water)
# A claim on one line: water weighs exactly 18.015 grams a mole.
assert mass(water) == exact("18.015")


@theorem
def nothing_is_lost():
    """Burning keeps every gram: the products weigh what the reactants did."""
    return mass(burn.reactants) == mass(burn.products)


# Runs last, and only once every claim above holds.
@main
def burn_hydrogen():
    print(burn)
`

const GROUPS = [
  { title: "Examples", folder: /^examples\/\w+\.totum\.py$/ },
  { title: "Experiments", folder: /^examples\/experiments\// },
  { title: "Library", folder: /^src\/lib\// },
].map(({ title, folder }) => ({
  title,
  programs: [...repository.examples, ...repository.library].filter(({ file }) =>
    folder.test(file)
  ),
}))

/** A program to start from: its text, and the name it was chosen by, if any. */
type Opened = { name: string; source: string; round: number }

export default function Play() {
  const [opened, setOpened] = useState<Opened>({
    name: "",
    source: FIRST,
    round: 0,
  })
  const [notice, setNotice] = useState("")
  const saving = useRef<ReturnType<typeof setTimeout>>(undefined)

  async function open(name: string) {
    clearTimeout(saving.current)
    const program = [...repository.examples, ...repository.library].find(
      (program) => program.name === name
    )
    try {
      const source = program ? await sourceOf(program.file) : FIRST
      setOpened(({ round }) => ({ name, source, round: round + 1 }))
      setNotice(name && !program ? `There is no program called ${name}` : "")
      history.replaceState(null, "", program ? `?program=${name}` : "./")
    } catch {
      setNotice("That program could not be downloaded. Try again")
    }
  }

  useEffect(() => {
    function read() {
      const code = location.hash.slice(1)
      const name = new URLSearchParams(location.search).get("program")
      if (code) {
        const source = decode(code)
        if (source === undefined) setNotice("This link is damaged")
        else setOpened(({ round }) => ({ name: "", source, round: round + 1 }))
      } else if (name) void open(name)
    }
    read()
    addEventListener("hashchange", read)
    return () => {
      removeEventListener("hashchange", read)
      clearTimeout(saving.current)
    }
  }, [])

  /** Keep the program in the address, so that a reload or a shared link brings it back. */
  function keep(source: string) {
    clearTimeout(saving.current)
    saving.current = setTimeout(
      () => history.replaceState(null, "", `./#${encode(source)}`),
      400
    )
  }

  async function copyLink(source: string) {
    try {
      await copyText(`${location.origin}${location.pathname}#${encode(source)}`)
      setNotice("Link copied")
    } catch {
      setNotice("Could not copy. Copy the address of this page instead")
    }
  }

  const latest = useRef(opened.source)
  useEffect(() => {
    latest.current = opened.source
  }, [opened])

  return (
    <>
      <h1 className="sr-only">Playground</h1>
      <div className="flex flex-wrap items-center gap-x-5 gap-y-2 border-b px-5 py-2.5 text-sm sm:px-8">
        <label className="flex items-center gap-2">
          Start from
          <select
            value={opened.name}
            onChange={(event) => void open(event.target.value)}
            className="h-9 max-w-56 rounded-lg border bg-background px-2 focus-visible:outline-2 focus-visible:outline-ring"
          >
            <option value="">a first program</option>
            {GROUPS.map(({ title, programs }) => (
              <optgroup key={title} label={title}>
                {programs.map(({ name, title }) => (
                  <option key={name} value={name}>
                    {title}
                  </option>
                ))}
              </optgroup>
            ))}
          </select>
        </label>
        <span className="text-muted-foreground" aria-live="polite">
          {notice}
        </span>
      </div>
      <Workbench
        key={opened.round}
        full
        program={opened.source}
        onEdit={(source) => {
          latest.current = source
          setNotice("")
          keep(source)
        }}
        tools={
          <button
            className="link"
            onClick={() => void copyLink(latest.current)}
          >
            Copy a link to this program
          </button>
        }
      />
    </>
  )
}

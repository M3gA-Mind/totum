import { useState } from "react"
import repository from "virtual:repository"

import { Docs } from "@/components/docs"
import {
  Choices,
  ExperimentAbout,
  ExperimentPicture,
  PICTURED,
} from "@/components/experiments"
import { addressOf } from "@/lib/site"

function List({ folder }: { folder: "examples/" | "examples/experiments/" }) {
  return (
    <ul className="mt-6">
      {repository.examples
        .filter(({ file, name }) => file === `${folder}${name}.totum.py`)
        .map(({ file, title, about }) => (
          <li key={file} className="border-t py-4">
            <a className="link text-lg font-semibold" href={addressOf(file)}>
              {title}
            </a>
            <p className="mt-1 leading-relaxed text-muted-foreground">
              {about.replace(/ Check this with .*/, "").replaceAll("`", "")}
            </p>
          </li>
        ))}
    </ul>
  )
}

/** Every experiment that has a picture, and buttons to choose which one is shown. */
function Deck() {
  const [shown, choose] = useState(PICTURED[0])
  return (
    <section className="mt-8 space-y-6">
      <Choices names={PICTURED} shown={shown} choose={choose} />
      <ExperimentPicture name={shown} />
      <ExperimentAbout name={shown} />
    </section>
  )
}

export default function Experiments({ path }: { path: string }) {
  return (
    <Docs path={path} title="Experiments">
      <p className="text-lg leading-relaxed">
        Famous experiments, done again as programs. Each one builds on the
        library and compares what comes out with what was measured. The
        measurement never goes into the formula that it tests. You can change
        any of them and run it here.
      </p>
      {PICTURED.length > 0 && <Deck />}
      <List folder="examples/experiments/" />
      <h2 className="mt-14 text-2xl font-bold tracking-tight">
        Shorter examples
      </h2>
      <List folder="examples/" />
    </Docs>
  )
}

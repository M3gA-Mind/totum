import repository from "virtual:repository"

import { Document } from "@/components/markdown"
import { WorldMap } from "@/components/world-map"
import { to } from "@/lib/site"
import { limits } from "@/lib/world"

export default function Library() {
  return (
    <div className="mx-auto w-full max-w-6xl px-5 pt-12 sm:px-8">
      <h1 className="text-4xl font-bold tracking-tight">The library</h1>
      <p className="mt-4 max-w-[44rem] text-lg leading-relaxed">
        Physics is not one set of rules. It is a set of theories, each good
        within a range, and each resting on a deeper one that takes over where
        it fails. The library writes them down in {repository.library.length}{" "}
        programs. Choose one to see what it rests on, or{" "}
        <a className="link" href={to("/derivations/")}>
          follow the proofs between laws
        </a>
        .
      </p>
      <div className="mt-12">
        <WorldMap initial="gases" />
      </div>
      <div className="mt-20 max-w-[46rem]">
        <Document source={limits} file="docs/specs/world.md" />
      </div>
    </div>
  )
}

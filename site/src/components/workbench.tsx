import { PlayIcon, SquareIcon } from "lucide-react"
import { type ReactNode, useEffect, useState } from "react"

import { highlight } from "@/components/code"
import type { EditorProps } from "@/components/editor"
import { Outcome } from "@/components/outcome"
import { Button } from "@/components/ui/button"
import {
  check,
  type Outcome as Checked,
  stop,
  Stopped,
  useLoaded,
} from "@/lib/checker"
import { encode } from "@/lib/share"
import { to } from "@/lib/site"
import { cn } from "@/lib/utils"

type State =
  | { step: "ready" | "running" }
  | { step: "done"; outcome: Checked }
  | { step: "broken"; reason: string }

const NO_LINES: number[] = []

/** A program that the reader can change and check, on the spot. */
export function Workbench({
  program,
  full = false,
  tools,
  onEdit,
}: {
  program: string
  /** Fill the window, with the outcome beside the program, as the playground does. */
  full?: boolean
  tools?: ReactNode
  onEdit?: (source: string) => void
}) {
  const start = program.trimEnd()
  const [source, setSource] = useState(start)
  const [state, setState] = useState<State>({ step: "ready" })
  const [lines, setLines] = useState(NO_LINES)
  const [Editor, setEditor] = useState<React.ComponentType<EditorProps>>()
  const loaded = useLoaded()
  const running = state.step === "running"

  useEffect(() => {
    let here = true
    // Without it the program can still be read and checked, so a failure needs no message.
    import("@/components/editor").then(
      (module) => here && setEditor(() => module.default),
      () => {}
    )
    return () => {
      here = false
    }
  }, [])

  function edit(changed: string) {
    setSource(changed)
    onEdit?.(changed)
  }

  async function run() {
    if (running) return
    setState({ step: "running" })
    try {
      const outcome = await check(source)
      setState({ step: "done", outcome })
      setLines(outcome.problems.map((problem) => problem.line))
    } catch (error) {
      setState(
        error instanceof Stopped
          ? { step: "ready" }
          : { step: "broken", reason: String(error) }
      )
    }
  }

  const editor = Editor ? (
    <Editor
      value={source}
      onChange={edit}
      onCheck={run}
      problemLines={lines}
      numbered={full}
    />
  ) : (
    <pre className="program">
      <code>{highlight(source)}</code>
    </pre>
  )

  const toolbar = (
    <div className="flex flex-wrap items-center gap-x-4 gap-y-2 border-t p-2.5">
      {running ? (
        <Button variant="outline" size="lg" onClick={stop}>
          <SquareIcon /> Stop
        </Button>
      ) : (
        <Button size="lg" onClick={run} title="Ctrl+Enter or ⌘+Enter">
          <PlayIcon /> Check
        </Button>
      )}
      <p className="text-sm text-muted-foreground" aria-live="polite">
        {running &&
          (loaded
            ? "Checking"
            : "Fetching Python, a few megabytes the first time")}
      </p>
      <div className="ml-auto flex flex-wrap items-center gap-x-4 text-sm">
        {source !== start && (
          <button className="link" onClick={() => edit(start)}>
            Start over
          </button>
        )}
        {tools}
        {!full && (
          <a className="link" href={`${to("/play/")}#${encode(source)}`}>
            Open in the playground
          </a>
        )}
      </div>
    </div>
  )

  const outcome =
    state.step === "done" ? (
      <Outcome
        outcome={state.outcome}
        className={full ? "h-full" : "max-h-96 border-t"}
      />
    ) : state.step === "broken" ? (
      <p className="border-t p-4 text-lithium">
        The checker stopped working. Check again to restart it. ({state.reason})
      </p>
    ) : null

  if (!full)
    return (
      <div className="overflow-hidden rounded-lg border bg-card">
        <div className="max-h-[52rem] overflow-auto">{editor}</div>
        {toolbar}
        {outcome}
      </div>
    )
  return (
    <div className="grid min-h-0 flex-1 grid-cols-[minmax(0,1fr)] lg:grid-cols-[minmax(0,3fr)_minmax(0,2fr)]">
      <div className="flex min-h-0 min-w-0 flex-col border-b lg:border-r lg:border-b-0">
        <div className="min-h-72 flex-1 overflow-auto">{editor}</div>
        {toolbar}
      </div>
      <div className={cn("min-h-0 overflow-auto", running && "opacity-50")}>
        {outcome ?? (
          <div className="max-w-md p-6 leading-relaxed text-muted-foreground">
            <p>
              Check the program, and what it claims and prints appears here.
            </p>
            <p className="mt-3">
              It runs in your browser, with the whole library, and nothing is
              sent anywhere.
            </p>
          </div>
        )}
      </div>
    </div>
  )
}

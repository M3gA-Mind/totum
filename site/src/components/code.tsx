import type { ReactNode } from "react"

import { stretches } from "@/lib/highlighting"

/** A program, coloured as the playground colours it. */
export function highlight(source: string): ReactNode[] {
  return stretches(source).map(([text, className], index) =>
    className ? (
      <span key={index} className={className}>
        {text}
      </span>
    ) : (
      text
    )
  )
}

export function Code({
  children,
  python = false,
}: {
  children: string
  python?: boolean
}) {
  const source = children.trimEnd()
  return (
    // Focusable, so that a wide program can be scrolled from the keyboard.
    <pre
      tabIndex={0}
      className="program rounded-lg border bg-card focus-visible:outline-2 focus-visible:outline-ring"
    >
      <code>{python ? highlight(source) : source}</code>
    </pre>
  )
}

import type { CSSProperties, ReactNode } from "react"

import { indentOf, stretches } from "@/lib/highlighting"

/**
 * A program, coloured as the playground colours it. Each line is its own block, so that a long
 * one wraps under its own indent rather than at the left edge.
 */
export function highlight(source: string): ReactNode[] {
  const lines: ReactNode[][] = [[]]
  stretches(source).forEach(([text, className], index) =>
    text.split("\n").forEach((part, at) => {
      if (at > 0) lines.push([])
      if (part)
        lines.at(-1)!.push(
          className ? (
            <span key={`${index}.${at}`} className={className}>
              {part}
            </span>
          ) : (
            part
          )
        )
    })
  )
  const texts = source.split("\n")
  return lines.map((parts, line) => (
    <span
      key={line}
      className="hanging"
      style={{ "--indent": `${indentOf(texts[line])}ch` } as CSSProperties}
    >
      {parts}
    </span>
  ))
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

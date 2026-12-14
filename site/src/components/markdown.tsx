import type { ReactNode } from "react"
import Markdown, { type Components } from "react-markdown"
import remarkGfm from "remark-gfm"

import { Code } from "@/components/code"
import { Workbench } from "@/components/workbench"
import { isProgram, slug } from "@/lib/markdown"
import { opening, resolveLink } from "@/lib/site"

type Node = { type: string; value?: string; children?: Node[] }

function textOf(node: Node | undefined): string {
  return node?.value ?? node?.children?.map(textOf).join("") ?? ""
}

function heading(Tag: "h2" | "h3" | "h4") {
  return function Heading({
    node,
    children,
  }: {
    node?: unknown
    children?: ReactNode
  }) {
    return <Tag id={slug(textOf(node as Node))}>{children}</Tag>
  }
}

const components: Components = {
  h1: () => null,
  h2: heading("h2"),
  h3: heading("h3"),
  h4: heading("h4"),
  code: ({ children }) => (
    <code className="rounded bg-muted px-1 py-0.5 font-mono text-[0.88em]">
      {children}
    </code>
  ),
  pre: ({ node }) => {
    const code = node?.children[0]
    const source = textOf(code as Node)
    const language =
      code?.type === "element" ? String(code.properties.className ?? "") : ""
    const python = language.includes("language-python")
    // The words after the language, which mdast-util-to-hast keeps beside the block.
    const meta = (code as { data?: { meta?: string } } | undefined)?.data?.meta
    return python && isProgram(meta) ? (
      <Workbench program={source} />
    ) : (
      <Code python={python}>{source}</Code>
    )
  },
  table: ({ children }) => (
    <div className="overflow-x-auto" tabIndex={0}>
      <table>{children}</table>
    </div>
  ),
}

/** A document of the repository. Its title is left to the page. */
export function Document({ source, file }: { source: string; file: string }) {
  return (
    <div className="prose">
      <Markdown
        remarkPlugins={[remarkGfm]}
        components={{
          ...components,
          a: ({ href = "", children }) => (
            <a
              className="link"
              href={resolveLink(href, file)}
              {...opening(resolveLink(href, file))}
            >
              {children}
            </a>
          ),
        }}
      >
        {source}
      </Markdown>
    </div>
  )
}

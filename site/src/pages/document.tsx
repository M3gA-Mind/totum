import { useMemo } from "react"

import { Docs } from "@/components/docs"
import { Document } from "@/components/markdown"
import { frontOf, headings } from "@/lib/markdown"
import repository from "virtual:repository"

import { GITHUB, to } from "@/lib/site"

export default function DocumentPage({
  path,
  title,
  file,
  source,
}: {
  path: string
  title: string
  file: string
  source: string
}) {
  const { description, body } = useMemo(() => frontOf(source), [source])
  const parts = useMemo(() => headings(body), [body])
  return (
    <Docs
      path={path}
      title={title}
      within={within(file)}
      description={description}
      headings={parts}
      source={`${GITHUB}/edit/main/${file}`}
    >
      <Document source={body} file={file} />
    </Docs>
  )
}

/** The page that a part of a split page belongs to, and the parts on either side of it. */
function within(file: string) {
  const here = repository.documents.find((d) => d.file === file)
  const parent = repository.documents.find(
    (d) => here && d.parts.includes(here.path)
  )
  if (!here || !parent) return undefined
  const link = (address: string | undefined) => {
    const document = repository.documents.find((d) => d.path === address)
    return document && { title: document.title, href: to(document.path) }
  }
  const at = parent.parts.indexOf(here.path)
  return {
    parent: { title: parent.title, href: to(parent.path) },
    previous: link(parent.parts[at - 1]),
    next: link(parent.parts[at + 1]),
  }
}

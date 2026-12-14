import { useMemo } from "react"

import { Docs } from "@/components/docs"
import { Document } from "@/components/markdown"
import { frontOf, headings } from "@/lib/markdown"
import { GITHUB } from "@/lib/site"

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
      description={description}
      headings={parts}
      source={`${GITHUB}/edit/main/${file}`}
    >
      <Document source={body} file={file} />
    </Docs>
  )
}

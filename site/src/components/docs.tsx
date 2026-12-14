import { type ReactNode, useEffect, useState } from "react"

import { SiteLinks } from "@/components/layout"
import type { Heading } from "@/lib/markdown"
import { cn } from "@/lib/utils"
import { opening } from "@/lib/site"

/** The heading that the reader has last scrolled past. */
function useCurrent(headings: Heading[]): string | undefined {
  const [current, setCurrent] = useState<string>()
  useEffect(() => {
    function update() {
      const passed = headings.filter(
        ({ id }) =>
          (document.getElementById(id)?.getBoundingClientRect().top ??
            Infinity) < 120
      )
      setCurrent(passed.at(-1)?.id)
    }
    update()
    addEventListener("scroll", update, { passive: true })
    return () => removeEventListener("scroll", update)
  }, [headings])
  return current
}

function OnThisPage({ headings }: { headings: Heading[] }) {
  const current = useCurrent(headings)
  const smallest = headings.length > 24 ? 2 : 3
  return (
    <nav aria-label="On this page">
      <h2 className="font-semibold">On this page</h2>
      <ul className="mt-2 space-y-1.5">
        {headings
          .filter(({ level }) => level <= smallest)
          .map(({ title, id, level }) => (
            <li key={id} className={cn(level === 3 && "pl-3")}>
              <a
                href={`#${id}`}
                aria-current={id === current ? "location" : undefined}
                className="rounded-sm text-muted-foreground hover:text-foreground aria-[current=location]:font-medium aria-[current=location]:text-violet"
              >
                {title}
              </a>
            </li>
          ))}
      </ul>
    </nav>
  )
}

type Link = { title: string; href: string }

/** The page that this one is a part of, and the parts before and after it. */
export type Within = { parent: Link; previous?: Link; next?: Link }

/** Links to the previous and next parts of a page that was split. */
function Turns({ within: { parent, previous, next } }: { within: Within }) {
  const card =
    "flex flex-col gap-1 rounded-lg border px-4 py-3 hover:border-violet"
  return (
    <nav
      aria-label={`Parts of ${parent.title}`}
      className="mt-16 grid gap-3 sm:grid-cols-2"
    >
      {previous ? (
        <a href={previous.href} className={card}>
          <span className="text-sm text-muted-foreground">Previous</span>
          <span className="font-medium">{previous.title}</span>
        </a>
      ) : (
        <a href={parent.href} className={card}>
          <span className="text-sm text-muted-foreground">Back to</span>
          <span className="font-medium">{parent.title}</span>
        </a>
      )}
      {next && (
        <a
          href={next.href}
          className={cn(card, "sm:col-start-2 sm:text-right")}
        >
          <span className="text-sm text-muted-foreground">Next</span>
          <span className="font-medium">{next.title}</span>
        </a>
      )}
    </nav>
  )
}

/** A page of documentation, with the whole site on its left and its own parts on its right. */
export function Docs({
  path,
  title,
  description,
  within,
  headings = [],
  aside,
  source,
  children,
}: {
  path: string
  title: string
  /** What the page is for, in a sentence, shown under its title. */
  description?: string
  /** For a part of a page that was split: that page, and the parts beside this one. */
  within?: Within
  headings?: Heading[]
  /** Navigation that replaces the list of all pages. */
  aside?: ReactNode
  /** Where the text can be changed on GitHub. */
  source?: string
  children: ReactNode
}) {
  return (
    <div className="mx-auto grid w-full max-w-[86rem] gap-x-12 px-5 sm:px-8 lg:grid-cols-[13rem_minmax(0,1fr)] xl:grid-cols-[13rem_minmax(0,1fr)_14rem]">
      <aside className="sticky top-14 hidden max-h-[calc(100vh-3.5rem)] self-start overflow-y-auto py-10 text-[0.9375rem] lg:block">
        {aside ?? (
          <nav aria-label="All pages" className="space-y-7">
            <SiteLinks path={path} parts />
          </nav>
        )}
      </aside>
      <article className="max-w-[46rem] min-w-0 py-10 [overflow-wrap:anywhere] lg:py-12">
        {within && (
          <a
            href={within.parent.href}
            className="mb-3 inline-block text-sm font-medium text-violet hover:underline"
          >
            {within.parent.title}
          </a>
        )}
        <h1 className="mb-7 text-4xl leading-tight font-bold tracking-tight text-balance [overflow-wrap:anywhere]">
          {title}
        </h1>
        {description && (
          <p className="-mt-3 mb-9 text-xl leading-relaxed text-pretty text-muted-foreground">
            {description}
          </p>
        )}
        {children}
        {within && <Turns within={within} />}
        {source && (
          <p className="mt-16 text-sm text-muted-foreground">
            Something wrong or unclear?{" "}
            <a className="link" href={source} {...opening(source)}>
              Change this page on GitHub
            </a>
            .
          </p>
        )}
      </article>
      <aside className="sticky top-14 hidden max-h-[calc(100vh-3.5rem)] self-start overflow-y-auto py-12 text-sm xl:block">
        {headings.length > 1 && <OnThisPage headings={headings} />}
      </aside>
    </div>
  )
}

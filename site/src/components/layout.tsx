import { MenuIcon, XIcon } from "lucide-react"
import { type ReactNode, useState } from "react"

import { Discord, GitHub, PyPI } from "@/components/join"
import { Logo } from "@/components/logo"
import { Search } from "@/components/search"
import { ThemeSwitch } from "@/components/theme"
import { opening, SECTIONS, to } from "@/lib/site"
import { cn } from "@/lib/utils"

const MAIN = [
  { title: "Learn", href: to("/learn/") },
  { title: "Reference", href: to("/reference/") },
  { title: "Library", href: to("/library/") },
  { title: "Experiments", href: to("/experiments/") },
  { title: "Playground", href: to("/play/") },
]

const quiet =
  "rounded-sm text-muted-foreground hover:text-foreground aria-[current=page]:font-medium aria-[current=page]:text-foreground"

/** How the links to PyPI, GitHub, and the Discord look in the bar: only their marks. */
const icon = {
  variant: "ghost",
  size: "icon-lg",
  className: "text-muted-foreground [&_svg:not([class*=size-])]:size-5",
} as const

function Bar({ path }: { path: string }) {
  const [open, setOpen] = useState(false)
  const links = MAIN.map(({ title, href }) => (
    <a
      key={title}
      href={href}
      aria-current={path.startsWith(href) ? "page" : undefined}
      onClick={() => setOpen(false)}
      className={quiet}
    >
      {title}
    </a>
  ))
  return (
    <header className="sticky top-0 z-30 border-b bg-background">
      <div className="flex h-14 items-center gap-6 px-5 sm:px-8">
        <a
          href={to("/")}
          className="flex items-center gap-2 text-xl font-bold tracking-tight"
        >
          <Logo className="h-[1.6rem] text-violet" />
          Totum
        </a>
        <nav
          aria-label="Main"
          className="hidden flex-1 gap-5 text-[0.9375rem] lg:flex"
        >
          {links}
        </nav>
        <div className="flex items-center gap-2 max-lg:ml-auto">
          <Search />
          <span className="flex">
            <span className="flex max-sm:hidden">
              <PyPI {...icon} aria-label="PyPI" title="PyPI" />
              <GitHub {...icon} aria-label="GitHub" title="GitHub" />
              <Discord {...icon} aria-label="Discord" title="Discord" />
            </span>
            <ThemeSwitch className={icon.className} />
          </span>
          <button
            className="rounded-lg border p-2 lg:hidden"
            aria-expanded={open}
            aria-label={open ? "Close the menu" : "Open the menu"}
            onClick={() => setOpen(!open)}
          >
            {open ? (
              <XIcon className="size-[1.1rem]" />
            ) : (
              <MenuIcon className="size-[1.1rem]" />
            )}
          </button>
        </div>
      </div>
      {open && (
        <nav
          aria-label="Main"
          className="grid gap-3 border-t px-5 py-4 text-lg lg:hidden"
        >
          {links}
          <span className="-ml-2 flex sm:hidden">
            <PyPI {...icon} aria-label="PyPI" title="PyPI" />
            <GitHub {...icon} aria-label="GitHub" title="GitHub" />
            <Discord {...icon} aria-label="Discord" title="Discord" />
          </span>
        </nav>
      )}
    </header>
  )
}

/**
 * Every page, by section. In the menu beside a page (`parts`), a page that was split also lists its
 * parts while the reader is in one of them.
 */
export function SiteLinks({ path, parts }: { path: string; parts?: boolean }) {
  return SECTIONS.map(({ title, items }) => (
    <div key={title}>
      <h2 className="font-semibold">{title}</h2>
      <ul className="mt-2 space-y-1.5">
        {items.map((item) => (
          <li key={item.title}>
            <a
              href={item.href}
              {...opening(item.href)}
              aria-current={path === item.href ? "page" : undefined}
              className={quiet}
            >
              {item.title}
            </a>
            {parts && item.parts && path.startsWith(item.href) && (
              <ul className="mt-1.5 ml-1 space-y-1.5 border-l pl-3">
                {item.parts.map((part) => (
                  <li key={part.href}>
                    <a
                      href={part.href}
                      aria-current={path === part.href ? "page" : undefined}
                      className={quiet}
                    >
                      {part.title}
                    </a>
                  </li>
                ))}
              </ul>
            )}
          </li>
        ))}
      </ul>
    </div>
  ))
}

export function Layout({
  path,
  bare,
  children,
}: {
  path: string
  /** Leave out the footer, for a page that fills the window. */
  bare?: boolean
  children: ReactNode
}) {
  return (
    <div className={cn("flex min-h-screen flex-col", bare && "lg:h-screen")}>
      <a
        href="#main"
        className="sr-only focus:not-sr-only focus:absolute focus:z-50 focus:bg-background focus:p-3"
      >
        Skip to the content
      </a>
      <Bar path={path} />
      <main id="main" className="flex min-h-0 flex-1 flex-col">
        {children}
      </main>
      {!bare && (
        <footer className="mt-24 border-t">
          <nav
            aria-label="All pages"
            className="mx-auto grid max-w-6xl grid-cols-2 gap-x-6 gap-y-10 px-5 py-12 text-[0.9375rem] sm:px-8 md:grid-cols-4"
          >
            <SiteLinks path={path} />
          </nav>
          <p className="mx-auto max-w-6xl px-5 pb-10 text-sm text-muted-foreground sm:px-8">
            Totum is made by{" "}
            <a
              className="link"
              href="https://github.com/tinyhumansai"
              {...opening("https://github.com/tinyhumansai")}
            >
              TinyHumans
            </a>{" "}
            and everyone who joins in. Its code is free under the GPL 3.0.
          </p>
        </footer>
      )}
    </div>
  )
}

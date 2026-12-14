/**
 * Dark or light. The site is dark until a visitor asks for light, and remembers what they chose.
 *
 * The choice is `data-theme` on `<html>`, which the stylesheet reads. A script in `index.html` sets
 * it before anything is drawn, so a page never flashes in the other one first.
 */
import { MoonIcon, SunIcon } from "lucide-react"
import { useSyncExternalStore } from "react"

import { Button } from "@/components/ui/button"

type Theme = "dark" | "light"

/** Where the choice is kept between visits. `index.html` reads the same key. */
const KEY = "theme"
/** The event sent on `window` when the theme changes, for what draws its own colours. */
export const THEME_CHANGED = "themechange"

function current(): Theme {
  return document.documentElement.dataset.theme === "light" ? "light" : "dark"
}

function watch(changed: () => void) {
  window.addEventListener(THEME_CHANGED, changed)
  return () => window.removeEventListener(THEME_CHANGED, changed)
}

function choose(theme: Theme) {
  document.documentElement.dataset.theme = theme
  try {
    localStorage.setItem(KEY, theme)
  } catch {
    // A browser that keeps nothing still switches, for this page.
  }
  window.dispatchEvent(new Event(THEME_CHANGED))
}

/** A button in the bar that turns the lights on, or off again. */
export function ThemeSwitch(props: { className?: string }) {
  // Pages are written ahead of time in the dark, so that is what they start from.
  const theme = useSyncExternalStore(watch, current, () => "dark" as const)
  const next: Theme = theme === "dark" ? "light" : "dark"
  const label = theme === "dark" ? "Turn the lights on" : "Turn the lights off"
  return (
    <Button
      variant="ghost"
      size="icon-lg"
      aria-label={label}
      title={label}
      onClick={() => choose(next)}
      {...props}
    >
      {theme === "dark" ? <SunIcon /> : <MoonIcon />}
    </Button>
  )
}

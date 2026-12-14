import { CheckIcon, CopyIcon } from "lucide-react"

import { useCopy } from "@/lib/copy"
import { cn } from "@/lib/utils"

/** One way to install Totum, ready to copy. */
function Command({
  tool,
  className,
  children,
}: {
  tool: string
  className: string
  children: string
}) {
  const { status, copy } = useCopy(children)
  return (
    <div
      className={cn(
        "flex h-12 items-center pr-1 pl-4 font-mono font-medium max-[22rem]:pl-3 max-[22rem]:text-[0.8125rem]",
        className
      )}
    >
      <code className="min-w-0 flex-1 overflow-x-auto whitespace-nowrap">
        <span aria-hidden className="mr-2 opacity-50 select-none max-sm:hidden">
          $
        </span>
        {children}
      </code>
      <span
        aria-live="polite"
        className={cn(
          "font-sans text-sm",
          status === "failed" ? "px-2" : "sr-only"
        )}
      >
        {status === "copied" && "Copied"}
        {status === "failed" && "Select it instead"}
      </span>
      <button
        onClick={copy}
        aria-label={`Copy the ${tool} command`}
        className="grid size-10 shrink-0 place-items-center rounded-md hover:bg-current/10 focus-visible:outline-2 focus-visible:-outline-offset-2 focus-visible:outline-current"
      >
        {status === "copied" ? (
          <CheckIcon className="size-5" />
        ) : (
          <CopyIcon className="size-5" />
        )}
      </button>
    </div>
  )
}

/** The commands that install Totum, as one block to choose from. */
export function Install() {
  return (
    <div className="max-w-[26rem] overflow-hidden rounded-lg">
      <Command tool="uv" className="hero-filled">
        uv tool install totum
      </Command>
      <Command tool="pip" className="hero-opposite">
        pip install totum
      </Command>
    </div>
  )
}

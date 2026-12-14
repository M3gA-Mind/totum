import {
  ArrowRightIcon,
  type LucideIcon,
  MinusIcon,
  PlusIcon,
} from "lucide-react"
import { type ReactNode, useEffect, useRef, useState } from "react"

import { highlight } from "@/components/code"
import { Formula } from "@/components/formula"
import { Button } from "@/components/ui/button"
import {
  BALANCED,
  inspect,
  PRODUCTS,
  REACTANTS,
  UNBALANCED,
} from "@/lib/balance"
import answers from "@/lib/scenes/answers.json"
import { glow, nameOf } from "@/lib/scenes/glow"
import { orbit } from "@/lib/scenes/orbit"
import { reaction } from "@/lib/scenes/reaction"
import { type Drawing, openScene, type Scene } from "@/lib/scenes/scene"
import { encode } from "@/lib/share"
import { to } from "@/lib/site"
import { cn } from "@/lib/utils"

/** What a visitor can do in one scene, and what the checker says about it now. */
type Play = {
  holds: boolean
  picture: ReactNode
  controls: ReactNode
  /** What the button that does it for the visitor says, and what it does. */
  solve: string
  settle(holds: boolean): void
  program: string
  says: string
}

function Picture<Choice>({
  drawing,
  choice,
  about,
}: {
  drawing: () => Drawing<Choice>
  choice: Choice
  about: string
}) {
  const canvas = useRef<HTMLCanvasElement>(null)
  const scene = useRef<Scene<Choice>>(null)

  useEffect(() => {
    const opened = openScene(canvas.current!, drawing())
    scene.current = opened
    return () => opened.close()
  }, [drawing])

  useEffect(() => {
    scene.current!.set(choice)
  }, [choice, drawing])

  return (
    <canvas
      ref={canvas}
      className="block size-full"
      role="img"
      aria-label={about}
    />
  )
}

function Stepper({
  label,
  value,
  least,
  most,
  onChange,
  children,
}: {
  label: string
  value: number
  least: number
  most: number
  onChange(value: number): void
  children: ReactNode
}) {
  const style =
    "size-9 rounded-full border-current/35 bg-transparent hover:bg-current/10 hover:text-current dark:border-current/35 dark:bg-transparent dark:hover:bg-current/10"
  return (
    <div role="group" aria-label={label}>
      <p className="text-3xl font-semibold whitespace-nowrap sm:text-5xl">
        {children}
      </p>
      <div className="mt-3 flex gap-1.5">
        <Button
          variant="outline"
          size="icon"
          className={style}
          aria-label={`${label}: less`}
          disabled={value <= least}
          onClick={() => onChange(value - 1)}
        >
          <MinusIcon />
        </Button>
        <Button
          variant="outline"
          size="icon"
          className={style}
          aria-label={`${label}: more`}
          disabled={value >= most}
          onClick={() => onChange(value + 1)}
        >
          <PlusIcon />
        </Button>
      </div>
    </div>
  )
}

/** A sign between two steppers, level with the middle of their capitals. */
function Sign({ icon: Icon }: { icon: LucideIcon }) {
  return (
    <span className="flex h-[1lh] items-center text-3xl opacity-60 sm:text-5xl">
      <Icon className="size-[0.75em]" strokeWidth={1.75} aria-hidden />
    </span>
  )
}

function useReaction(): Play {
  const [choice, setChoice] = useState({
    coefficients: UNBALANCED,
    balanced: false,
  })
  const { coefficients, balanced } = choice
  const found = inspect(coefficients)
  const set = (coefficients: number[]) =>
    setChoice({ coefficients, balanced: inspect(coefficients).balanced })
  const term = (i: number) => {
    const { formula } = [...REACTANTS, ...PRODUCTS][i]
    return (
      <Stepper
        label={`Molecules of ${formula}`}
        value={coefficients[i]}
        least={1}
        most={6}
        onChange={(value) => set(coefficients.with(i, value))}
      >
        <span className="mr-[0.25em]">{coefficients[i]}</span>
        <Formula>{formula}</Formula>
      </Stepper>
    )
  }
  const line = `burn = reaction(${found.code})`
  return {
    holds: balanced,
    picture: (
      <Picture
        drawing={reaction}
        choice={choice}
        about={
          balanced
            ? "Every atom has found a place in carbon dioxide and water"
            : "Methane and oxygen, beside empty outlines of carbon dioxide and water"
        }
      />
    ),
    // Two groups, so that a narrow screen breaks the line at the arrow.
    controls: (
      <>
        <div className="flex gap-x-4 sm:gap-x-7">
          {term(0)}
          <Sign icon={PlusIcon} />
          {term(1)}
        </div>
        <div className="flex gap-x-4 sm:gap-x-7">
          <Sign icon={ArrowRightIcon} />
          {term(2)}
          <Sign icon={PlusIcon} />
          {term(3)}
        </div>
      </>
    ),
    solve: "Balance it for me",
    settle: (holds) => set(holds ? BALANCED : UNBALANCED),
    program: `# Methane burns in oxygen, and gives carbon dioxide and water.
# A reaction never makes or destroys an atom, so the checker refuses
# one whose two sides do not have the same atoms.
${line}
`,
    says: balanced
      ? "burn.totum.py: ok (0 theorems)"
      : [
          `burn.totum.py:4: error: not balanced: ${found.reaction}`,
          ...found.problems,
        ].join("\n"),
  }
}

/** Fill the gaps of a program, in order. */
function fill(program: string, ...values: number[]): string {
  return values.reduce((text, value) => text.replace("{}", `${value}`), program)
}

function useGlow(): Play {
  const [choice, setChoice] = useState({
    upper: 2,
    lower: 1,
    nanometres: answers.glow.nanometres["2 1"],
  })
  const { upper, lower, nanometres } = choice
  const set = (upper: number, lower: number) => {
    const key = `${upper} ${lower}` as keyof typeof answers.glow.nanometres
    setChoice({ upper, lower, nanometres: answers.glow.nanometres[key] })
  }
  const says =
    answers.glow.says[`${upper} ${lower}` as keyof typeof answers.glow.says]
  const program = fill(answers.glow.program, upper, lower)
  return {
    holds: says.includes(": ok"),
    picture: (
      <Picture
        drawing={glow}
        choice={choice}
        about={`The places where the electron of a hydrogen atom may be found, as it falls from level ${upper} to level ${lower} and gives off ${nameOf(nanometres)} light`}
      />
    ),
    controls: (
      <div className="flex flex-wrap items-baseline gap-x-4 gap-y-5 sm:gap-x-7">
        <Stepper
          label="Level it falls from"
          value={upper}
          least={lower + 1}
          most={6}
          onChange={(value) => set(value, lower)}
        >
          <span className="mr-[0.25em] font-normal opacity-70">level</span>
          {upper}
        </Stepper>
        <Sign icon={ArrowRightIcon} />
        <Stepper
          label="Level it falls to"
          value={lower}
          least={1}
          most={upper - 1}
          onChange={(value) => set(upper, value)}
        >
          {lower}
        </Stepper>
        <p className="text-lg sm:ml-4">
          {nanometres.toLocaleString("en")} nm{" "}
          <span className="opacity-75">{nameOf(nanometres)}</span>
        </p>
      </div>
    ),
    solve: "Make it red",
    settle: (holds) => (holds ? set(3, 2) : set(2, 1)),
    program,
    says,
  }
}

function useOrbit(): Play {
  const [speed, setSpeed] = useState(5)
  const says = answers.orbit.says[`${speed}` as keyof typeof answers.orbit.says]
  const program = fill(answers.orbit.program, speed)
  const holds = says.includes(": ok")
  const fate = holds
    ? "stays in orbit"
    : says.includes("ground")
      ? "falls to the ground"
      : "never comes back"
  return {
    holds,
    picture: (
      <Picture
        drawing={orbit}
        choice={speed}
        about={`Something thrown at ${speed} kilometres per second above the Earth ${fate}`}
      />
    ),
    controls: (
      <div className="flex flex-wrap items-baseline gap-x-7 gap-y-5">
        <Stepper
          label="Speed in kilometres per second"
          value={speed}
          least={4}
          most={12}
          onChange={setSpeed}
        >
          {speed}
          <span className="ml-[0.25em] font-normal opacity-70">km/s</span>
        </Stepper>
        <p className="text-lg">{fate}</p>
      </div>
    ),
    solve: "Put it in orbit",
    settle: (holds) => setSpeed(holds ? 9 : 5),
    program,
    says,
  }
}

const SCENES = [
  {
    title: "Chemistry",
    task: "Burn some methane. Change the numbers until every atom on the left has a place on the right.",
  },
  {
    title: "Quantum",
    task: "The electron of hydrogen gives off light when it falls to a lower level. Choose a fall that glows red.",
  },
  {
    title: "Gravity",
    task: "Throw something sideways, 1000 km above the ground. Make it stay up, and not fly off for good.",
  },
]

/** A claim to make true by hand. The solution is violet until it holds. */
export function Hero({ children }: { children: ReactNode }) {
  const [at, setAt] = useState(0)
  const { holds, picture, controls, solve, settle, program, says } = [
    useReaction(),
    useGlow(),
    useOrbit(),
  ][at]

  return (
    <section className="hero" data-clear={holds}>
      <div className="mx-auto grid max-w-[80rem] grid-cols-[minmax(0,1fr)] px-5 pt-12 sm:px-8 lg:grid-cols-[minmax(0,10fr)_minmax(0,11fr)] lg:pt-8">
        <div className="self-center">
          {children}
          <div
            role="group"
            aria-label="What to try"
            className="mt-8 flex max-w-[26rem] rounded-full border border-current/30 p-1"
          >
            {SCENES.map(({ title }, i) => (
              <button
                key={title}
                aria-pressed={i === at}
                onClick={() => setAt(i)}
                className="hero-choice flex-1 rounded-full px-2 py-1.5 font-medium focus-visible:outline-2 focus-visible:outline-current sm:px-4"
              >
                {title}
              </button>
            ))}
          </div>
          <p className="mt-4 min-h-[3.5em] max-w-[30rem] text-lg leading-relaxed">
            {SCENES[at].task}
          </p>
        </div>
        <div
          key={at}
          className="h-72 max-lg:-mx-5 max-lg:mt-4 sm:h-96 lg:mr-[calc((min(100vw,80rem)-100vw)/2-2rem)] lg:h-[26rem]"
        >
          {picture}
        </div>
      </div>

      <div className="mx-auto flex max-w-[80rem] flex-wrap items-center justify-between gap-x-8 gap-y-7 px-5 pt-5 pb-8 sm:px-8">
        <div className="flex flex-wrap gap-x-4 gap-y-6 sm:gap-x-7">
          {controls}
        </div>
        <Button
          className={cn(
            "h-12 px-6 text-base",
            "border-current/40 bg-transparent text-current hover:border-current hover:bg-transparent"
          )}
          onClick={() => settle(!holds)}
        >
          {holds ? "Start again" : solve}
        </Button>
      </div>

      <div className="hero-says">
        <div className="mx-auto grid max-w-[80rem] gap-x-12 gap-y-2 px-5 py-5 font-mono text-sm leading-relaxed sm:px-8 lg:grid-cols-2">
          <div>
            <pre className="hero-program">
              <code>{highlight(program.trimEnd())}</code>
            </pre>
            <a
              className="mt-2 inline-block font-sans underline decoration-current/40 underline-offset-4 hover:decoration-current"
              href={`${to("/play/")}#${encode(program)}`}
            >
              Open the program
            </a>
          </div>
          {/* Tall enough for three problems, so the page never jumps. */}
          <p
            aria-live="polite"
            className="min-h-[8em] whitespace-pre-wrap sm:min-h-[6.5em]"
          >
            {says}
          </p>
        </div>
      </div>
    </section>
  )
}

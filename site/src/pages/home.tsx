import type { ReactNode } from "react"
import repository from "virtual:repository"

import { Code } from "@/components/code"
import { Install } from "@/components/install"
import { Discord, Forum } from "@/components/join"
import { DoubleSlit } from "@/components/double-slit"
import { Hero } from "@/components/hero"
import { Button } from "@/components/ui/button"
import { Workbench } from "@/components/workbench"
import { WorldMap } from "@/components/world-map"
import { addressOf, GITHUB, to } from "@/lib/site"

const PROGRAM = `# The laws of gases, from the library.
gases = use("gases")

# Methane burns in oxygen. A reaction that loses or makes an atom is refused.
burn = reaction(methane + 2 * oxygen >> carbon_dioxide + 2 * water)

@theorem
def nothing_is_lost():
    """Burning keeps every gram: the products weigh what the reactants did."""
    return mass(burn.reactants) == mass(burn.products)

@theorem
def a_mole_of_gas_fills_a_bucket():
    """A mole of gas at room temperature and pressure takes up less than 20 litres."""
    # Pressure, amount, and temperature: a room, more or less.
    room = quantity("1 bar"), quantity("1 mol"), quantity("298 K")
    return gases.ideal_gas_volume(*room) < quantity("20 L")

# Runs last, and only once every claim above holds.
@main
def burn_methane():
    print(burn)
`

const EXPERIMENTS = [
  "trinity_test",
  "eclipse_of_1919",
  "oil_drop",
  "bell_test",
  "burning_mercury",
  "weighing_the_earth",
  "michelson_morley",
]

function Part({
  title,
  text,
  wide,
  children,
}: {
  title: string
  text: ReactNode
  /** Put the text above what it is about, rather than beside it. */
  wide?: boolean
  children: ReactNode
}) {
  return (
    <section
      className={
        wide
          ? "mt-28"
          : "mt-28 grid gap-x-14 gap-y-8 lg:grid-cols-[minmax(0,2fr)_minmax(0,3fr)]"
      }
    >
      <div className={wide ? "mb-12 max-w-[42rem]" : ""}>
        <h2 className="text-3xl leading-tight font-bold tracking-tight text-balance">
          {title}
        </h2>
        <div className="mt-4 space-y-4 text-[1.0625rem] leading-relaxed">
          {text}
        </div>
      </div>
      <div className="min-w-0">{children}</div>
    </section>
  )
}

export default function Home() {
  return (
    <>
      <Hero>
        <h1 className="max-w-[15em] text-4xl leading-[1.08] font-bold tracking-tight text-balance sm:text-5xl">
          A programming language to understand our entire world
        </h1>
        <p className="mt-5 max-w-[34rem] text-lg leading-relaxed">
          The laws of nature are built in, from quarks to the cosmos. Write
          down what you believe about the world, and Totum checks whether it
          holds.
        </p>
        <div className="mt-6">
          <Install />
        </div>
      </Hero>

      <div className="mx-auto w-full max-w-6xl px-5 sm:px-8">
        <Part
          title="Say what is true, and have it checked"
          text={
            <>
              <p>
                A theorem is a claim that the checker works out, exactly or with
                guaranteed bounds on the error. A false one is an error.
              </p>
              <p>
                One of these is false, as a mole of gas needs more room than
                that. Check it, then make the bucket bigger.
              </p>
              <p>
                <a className="link font-medium" href={to("/learn/")}>
                  Learn the language in fifteen minutes
                </a>
              </p>
            </>
          }
        >
          <Workbench program={PROGRAM} />
        </Part>

        <Part
          wide
          title="From quarks to the cosmos"
          text={
            <p>
              The library holds {repository.library.length} programs, each a
              theory that says where it stops working. The lines lead to the
              deeper theory that takes over there.
            </p>
          }
        >
          <WorldMap initial="molecular_orbitals" />
        </Part>

        <Part
          title="Do the experiment again"
          text={
            <>
              <p>
                Fire electrons at two slits, one at a time. Each lands in one
                spot, and yet stripes appear. Record which slit each one took,
                and the stripes are gone.
              </p>
              <p>
                This picture uses the textbook formula. The{" "}
                <a className="link" href={to("/experiments/double_slit/")}>
                  program
                </a>{" "}
                does not know it, and finds the stripes by adding an amplitude
                for every path.
              </p>
              <ul className="space-y-1.5">
                {repository.examples
                  .filter(({ name }) => EXPERIMENTS.includes(name))
                  .map(({ file, name, title }) => (
                    <li key={name}>
                      <a className="link" href={addressOf(file)}>
                        {title}
                      </a>
                    </li>
                  ))}
                <li>
                  <a className="link font-medium" href={to("/experiments/")}>
                    All experiments
                  </a>
                </li>
              </ul>
            </>
          }
        >
          <DoubleSlit />
        </Part>

        <Part
          title="Use it on your own machine"
          text={
            <>
              <p>
                With{" "}
                <a className="link" href="https://docs.astral.sh/uv/">
                  uv
                </a>
                , nothing has to be installed first. Programs are Python files
                whose names end in .totum.py. Checking one runs it, so only check
                programs you trust.
              </p>
              <p>
                Working with an agent?{" "}
                <a className="link" href={to("/agents/")}>
                  Give it this prompt
                </a>
                , and it can check its own science.
              </p>
            </>
          }
        >
          <Code>{"uvx totum water.totum.py"}</Code>
          <div className="mt-4">
            <Code>
              {
                "2 H2 + O2 -> 2 H2O\nwater.totum.py: ok (1 assertions, 0 theorems)"
              }
            </Code>
          </div>
        </Part>

        <Part
          title="Know what a check means"
          text={
            <p>
              The{" "}
              <a className="link" href={to("/library/#what-nobody-knows")}>
                library says
              </a>{" "}
              what is missing from it, and what nobody knows.
            </p>
          }
        >
          <div className="space-y-4 text-[1.0625rem] leading-relaxed">
            <p>
              Each theorem is about the particular substances, amounts, and
              steps it names. Totum does not prove statements about every
              reaction, and it does not know whether a balanced reaction really
              happens.
            </p>
            <p>
              It takes the laws of nature as given and tests cases against them.
              Where a claim rests on a measurement, the checker says so.
            </p>
          </div>
        </Part>

        <Part
          title="Come and talk about it"
          text={
            <p>
              Totum is young, and most of the world is not in it yet. Bring a
              question, a program, or a law that we missed.
            </p>
          }
        >
          <div className="flex flex-wrap gap-3 lg:pt-1">
            <Forum className="h-11 gap-2 px-5 text-base">Open the forum</Forum>
            <Discord variant="outline" className="h-11 gap-2 px-5 text-base">
              Join the Discord
            </Discord>
            <Button asChild variant="outline" className="h-11 px-5 text-base">
              <a href={GITHUB}>Read the code on GitHub</a>
            </Button>
            <Button asChild variant="outline" className="h-11 px-5 text-base">
              <a href={to("/community/")}>Find something to add</a>
            </Button>
          </div>
        </Part>
      </div>
    </>
  )
}

/**
 * How programs are coloured, in a page and in the playground alike.
 *
 * Python's own parser finds what each piece of text is: a keyword, a string, the name of a new
 * function. The names that Totum gives a program are then told apart by their text, as the parser
 * cannot know them: words of the language such as `molecule`, the elements such as `C`, and the
 * common molecules such as `water`.
 */
import type { Tree } from "@lezer/common"
import {
  highlightTree,
  styleTags,
  tagHighlighter,
  tags,
} from "@lezer/highlight"
import { parser } from "@lezer/python"
import vocabulary from "virtual:vocabulary"

/** What Python's parser leaves untold: decorators such as `@theorem`, and docstrings. */
export const programTags = styleTags({
  "Decorator/VariableName Decorator/MemberExpression/PropertyName": tags.meta,
  // A string on a line of its own can only be there to be read.
  "ExpressionStatement/String": tags.docString,
})

const highlighter = tagHighlighter([
  { tag: tags.lineComment, class: "tok-comment" },
  { tag: tags.docString, class: "tok-docstring" },
  { tag: [tags.string, tags.special(tags.string)], class: "tok-string" },
  { tag: [tags.number, tags.bool, tags.null], class: "tok-number" },
  { tag: tags.meta, class: "tok-mark" },
  {
    tag: [
      tags.controlKeyword,
      tags.operatorKeyword,
      tags.definitionKeyword,
      tags.moduleKeyword,
      tags.keyword,
    ],
    class: "tok-keyword",
  },
  {
    tag: [
      tags.function(tags.definition(tags.variableName)),
      tags.definition(tags.className),
    ],
    class: "tok-definition",
  },
  {
    tag: [tags.function(tags.variableName), tags.function(tags.propertyName)],
    class: "tok-call",
  },
  { tag: tags.variableName, class: "tok-name" },
  {
    tag: [
      tags.arithmeticOperator,
      tags.bitwiseOperator,
      tags.compareOperator,
      tags.updateOperator,
      tags.definitionOperator,
    ],
    class: "tok-operator",
  },
  {
    tag: [
      tags.paren,
      tags.squareBracket,
      tags.brace,
      tags.separator,
      tags.derefOperator,
      tags.punctuation,
    ],
    class: "tok-punctuation",
  },
])

/** Python's own functions, which every program has without importing them. */
const BUILTINS = new Set(
  "abs all any bool dict divmod enumerate filter float frozenset int isinstance len list map max min next pow print range repr reversed round set sorted str sum tuple type zip".split(
    " "
  )
)
const WORDS = new Set(vocabulary.words)
const ELEMENTS = new Set(vocabulary.elements)
const MOLECULES = new Set(vocabulary.molecules)

/** The class of a name, once its text is known. */
function nameClass(name: string, parsed: string): string {
  if (ELEMENTS.has(name)) return "tok-element"
  if (MOLECULES.has(name)) return "tok-molecule"
  if (WORDS.has(name)) return "tok-word"
  if (BUILTINS.has(name)) return "tok-builtin"
  return parsed
}

const NAMES = new Set(["tok-name", "tok-call"])

const parse = (source: string): Tree =>
  parser.configure({ props: [programTags] }).parse(source)

/**
 * Calls `paint` for every coloured stretch of `source` between `from` and `to`, in order.
 * `tree` is the program as Python's parser read it, with `programTags`.
 */
export function colour(
  tree: Tree,
  source: string,
  paint: (from: number, to: number, className: string) => void,
  from = 0,
  to = source.length
) {
  highlightTree(
    tree,
    highlighter,
    (start, end, className) => {
      if (!NAMES.has(className)) return paint(start, end, className)
      // Neighbouring names of one kind may come as one stretch, so each is looked up alone.
      const text = source.slice(start, end)
      for (const word of text.matchAll(/\w+/g)) {
        const kind = nameClass(word[0], className)
        // A program's own variables stay the colour of the text, and need no element of their own.
        if (kind !== "tok-name")
          paint(start + word.index, start + word.index + word[0].length, kind)
      }
    },
    from,
    to
  )
}

/** How many spaces a line starts with, which its wrapped parts are indented past. */
export function indentOf(line: string): number {
  return /^ */.exec(line)![0].length
}

/** The stretches of a whole program, each with its class, and the text between them unclassed. */
export function stretches(source: string): [string, string | undefined][] {
  const parts: [string, string | undefined][] = []
  let end = 0
  colour(parse(source), source, (from, to, className) => {
    if (from > end) parts.push([source.slice(end, from), undefined])
    parts.push([source.slice(from, to), className])
    end = to
  })
  if (end < source.length) parts.push([source.slice(end), undefined])
  return parts
}

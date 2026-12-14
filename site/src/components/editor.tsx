import { defaultKeymap, history, historyKeymap } from "@codemirror/commands"
import { pythonLanguage } from "@codemirror/lang-python"
import {
  bracketMatching,
  indentOnInput,
  indentUnit,
  syntaxTree,
} from "@codemirror/language"
import {
  EditorState,
  RangeSetBuilder,
  StateEffect,
  StateField,
} from "@codemirror/state"
import {
  Decoration,
  type DecorationSet,
  drawSelection,
  EditorView,
  keymap,
  lineNumbers,
  ViewPlugin,
  type ViewUpdate,
} from "@codemirror/view"
import { useEffect, useRef } from "react"

import { colour, indentOf, programTags } from "@/lib/highlighting"

/** Python, with decorators and docstrings told apart, as on the rest of the site. */
const program = pythonLanguage.configure({ props: [programTags] })

function colours(view: EditorView): DecorationSet {
  const builder = new RangeSetBuilder<Decoration>()
  const tree = syntaxTree(view.state)
  const source = view.state.doc.toString()
  for (const { from, to } of view.visibleRanges)
    colour(
      tree,
      source,
      (start, end, className) =>
        builder.add(start, end, Decoration.mark({ class: className })),
      from,
      to
    )
  return builder.finish()
}

function indents(view: EditorView): DecorationSet {
  const builder = new RangeSetBuilder<Decoration>()
  for (const { from, to } of view.visibleRanges)
    for (let at = from; at <= to;) {
      const line = view.state.doc.lineAt(at)
      builder.add(
        line.from,
        line.from,
        Decoration.line({
          class: "hanging",
          attributes: { style: `--indent: ${indentOf(line.text)}ch` },
        })
      )
      at = line.to + 1
    }
  return builder.finish()
}

/** Wraps each long line under its own indent, as on the rest of the site. */
const hanging = ViewPlugin.fromClass(
  class {
    decorations: DecorationSet
    constructor(view: EditorView) {
      this.decorations = indents(view)
    }
    update(update: ViewUpdate) {
      if (update.docChanged || update.viewportChanged)
        this.decorations = indents(update.view)
    }
  },
  { decorations: (plugin) => plugin.decorations }
)

/** Colours what is in view, again whenever the text, the view, or the parse changes. */
const colouring = ViewPlugin.fromClass(
  class {
    decorations: DecorationSet
    constructor(view: EditorView) {
      this.decorations = colours(view)
    }
    update(update: ViewUpdate) {
      if (
        update.docChanged ||
        update.viewportChanged ||
        syntaxTree(update.state) !== syntaxTree(update.startState)
      )
        this.decorations = colours(update.view)
    }
  },
  { decorations: (plugin) => plugin.decorations }
)

const markLines = StateEffect.define<number[]>()

/** The lines with problems, until the program is changed. */
const marked = StateField.define<DecorationSet>({
  create: () => Decoration.none,
  update(lines, change) {
    for (const effect of change.effects)
      if (effect.is(markLines))
        return Decoration.set(
          [...new Set(effect.value)]
            .filter((line) => line >= 1 && line <= change.state.doc.lines)
            .sort((a, b) => a - b)
            .map((line) =>
              Decoration.line({ class: "cm-problem" }).range(
                change.state.doc.line(line).from
              )
            )
        )
    return change.docChanged ? Decoration.none : lines
  },
  provide: (field) => EditorView.decorations.from(field),
})

export type EditorProps = {
  value: string
  onChange(value: string): void
  onCheck(): void
  problemLines: number[]
  numbered: boolean
}

export default function Editor({
  value,
  onChange,
  onCheck,
  problemLines,
  numbered,
}: EditorProps) {
  const place = useRef<HTMLDivElement>(null)
  const view = useRef<EditorView>(null)
  const latest = useRef({ value, onChange, onCheck })

  useEffect(() => {
    latest.current = { value, onChange, onCheck }
  })

  useEffect(() => {
    const editor = new EditorView({
      parent: place.current!,
      state: EditorState.create({
        doc: latest.current.value,
        extensions: [
          keymap.of([
            {
              key: "Mod-Enter",
              run: () => {
                latest.current.onCheck()
                return true
              },
            },
            // Tab moves on to the buttons, as it does everywhere else on the page.
            ...defaultKeymap,
            ...historyKeymap,
          ]),
          history(),
          drawSelection(),
          indentOnInput(),
          bracketMatching(),
          indentUnit.of("    "),
          // Long lines wrap, as they do in the program before the editor loads.
          EditorView.lineWrapping,
          hanging,
          program,
          colouring,
          marked,
          numbered ? lineNumbers() : [],
          EditorView.contentAttributes.of({ "aria-label": "Program" }),
          EditorView.updateListener.of((update) => {
            if (update.docChanged)
              latest.current.onChange(update.state.doc.toString())
          }),
        ],
      }),
    })
    view.current = editor
    return () => editor.destroy()
  }, [numbered])

  useEffect(() => {
    const editor = view.current!
    if (editor.state.doc.toString() !== value)
      editor.dispatch({
        changes: { from: 0, to: editor.state.doc.length, insert: value },
      })
  }, [value])

  useEffect(() => {
    view.current!.dispatch({ effects: markLines.of(problemLines) })
  }, [problemLines])

  return <div ref={place} className="h-full" />
}

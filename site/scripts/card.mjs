/** Draws the picture that goes with a link to a page, when it is shared somewhere. */

import { readFileSync } from "node:fs"
import { createRequire } from "node:module"
import satori from "satori"
import sharp from "sharp"

export const WIDTH = 1200
export const HEIGHT = 630

const { resolve } = createRequire(import.meta.url)
const font = (weight) => ({
  name: "Schibsted Grotesk",
  weight,
  style: "normal",
  data: readFileSync(
    resolve(
      `@fontsource/schibsted-grotesk/files/schibsted-grotesk-latin-${weight}-normal.woff`
    )
  ),
})
const fonts = [font(400), font(700)]

/** Light, body, and shade, as in the scenes on the front page. */
const PAINT = {
  C: ["#a79db0", "#3b3542", "#120d16"],
  H: ["#ffffff", "#eee6f3", "#a58db3"],
  O: ["#ffb3ab", "#e5484d", "#7d1230"],
  Earth: ["#d8f3ff", "#3f86c9", "#0c1c4d"],
}

const paints = Object.entries(PAINT)
  .map(
    ([name, [light, body, shade]]) =>
      `<radialGradient id="${name}" cx=".45" cy=".42" r=".6" fx=".34" fy=".29">
        <stop offset="0" stop-color="${light}"/>
        <stop offset=".4" stop-color="${body}"/>
        <stop offset="1" stop-color="${shade}"/>
      </radialGradient>`
  )
  .join("")

const ball = (paint, x, y, r) =>
  `<circle cx="${x}" cy="${y}" r="${r}" fill="url(#${paint})"/>`

/** The same numbers on every build, so that a picture changes only when its page does. */
function dice(seed) {
  let state = seed
  return () => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0
    return state / 2 ** 32
  }
}

/** Methane and water, from back to front. */
function molecules() {
  return [
    ball("H", 1012, 98, 43),
    ball("C", 972, 168, 70),
    ball("H", 898, 138, 45),
    ball("H", 1050, 196, 47),
    ball("H", 950, 246, 50),
    ball("H", 902, 486, 49),
    ball("O", 968, 438, 74),
    ball("H", 1050, 478, 50),
  ].join("")
}

/** Where the electron of hydrogen may be found in its second level (2p). */
function cloud() {
  const roll = dice(7)
  const tilt = 0.42
  const dots = Array.from({ length: 2600 }, () => {
    // The distance squared times the wave squared is r^4 e^-r: a sum of five waits.
    let r = 0
    for (let i = 0; i < 5; i++) r -= Math.log(1 - roll())
    const up = Math.cbrt(roll() * 2 - 1)
    const turn = roll() * Math.PI * 2
    const side = r * Math.sqrt(1 - up * up) * Math.cos(turn)
    const deep = r * Math.sqrt(1 - up * up) * Math.sin(turn)
    const x = 972 + 27 * (side * Math.cos(tilt) - r * up * Math.sin(tilt))
    const y = 315 + 27 * (side * Math.sin(tilt) + r * up * Math.cos(tilt))
    const near = Math.max(0, Math.min(1, 0.5 + deep / 16))
    return `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${(1.2 + near).toFixed(2)}" opacity="${(0.3 + near * 0.6).toFixed(2)}"/>`
  })
  return `<g fill="#fff">${dots.join("")}</g>${ball("O", 972, 315, 11)}`
}

/** Something that stays up, around the Earth. */
function orbit() {
  const roll = dice(3)
  const stars = Array.from(
    { length: 70 },
    () =>
      `<circle cx="${720 + roll() * 480}" cy="${roll() * HEIGHT}" r="${0.7 + roll() * 1.3}" opacity="${0.25 + roll() * 0.45}"/>`
  )
  return `<g fill="#fff">${stars.join("")}</g>
    <g transform="rotate(-24 960 315)" fill="none" stroke="#fff">
      <ellipse cx="960" cy="315" rx="212" ry="178" stroke-width="2.5" opacity=".5"/>
      <path d="M1066 161A212 178 0 0 1 1172 315" stroke-width="5" stroke-linecap="round"/>
      <circle cx="1172" cy="315" r="10" fill="#fff" stroke="none"/>
    </g>
    ${ball("Earth", 914, 336, 104)}`
}

const ART = { molecules, cloud, orbit }

const box = (style, children) => ({
  type: "div",
  props: { style: { display: "flex", ...style }, children },
})

/** The words, as outlines, so that drawing them needs no typeface. */
function words({ heading, about, section }) {
  const size = heading.length < 22 ? 84 : heading.length < 48 ? 64 : 50
  return satori(
    box(
      {
        width: 800,
        height: HEIGHT,
        boxSizing: "border-box",
        padding: "64px 0 64px 72px",
        flexDirection: "column",
        justifyContent: "space-between",
        color: "#fff",
        fontFamily: "Schibsted Grotesk",
      },
      [
        box({ paddingLeft: 66, fontSize: 36 }, [
          box({ fontWeight: 700, letterSpacing: "-0.02em" }, "Totum"),
          box({ marginLeft: 18, opacity: 0.7 }, section ?? ""),
        ]),
        box({ flexDirection: "column", width: 660 }, [
          box(
            {
              fontSize: size,
              fontWeight: 700,
              lineHeight: 1.06,
              letterSpacing: "-0.03em",
            },
            heading
          ),
          {
            type: "div",
            props: {
              style: {
                display: "block",
                marginTop: 26,
                fontSize: 30,
                lineHeight: 1.4,
                opacity: 0.85,
                lineClamp: 3,
              },
              children: about,
            },
          },
        ]),
      ]
    ),
    { width: 800, height: HEIGHT, fonts }
  )
}

/** A JPEG of one card. `art` is one of the pictures above. */
export async function card({ heading, about, section, art }) {
  const logo = readFileSync(
    new URL("../public/favicon.svg", import.meta.url),
    "utf8"
  )
  // The favicon without its tile: the mark itself, at the top left.
  const mark = /<g [^>]*>([\s\S]*?)<\/g>/.exec(logo)[1]
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${WIDTH}" height="${HEIGHT}" viewBox="0 0 ${WIDTH} ${HEIGHT}">
    <defs>
      ${paints}
      <radialGradient id="solution" gradientUnits="userSpaceOnUse" cx="960" cy="290" r="860">
        <stop offset="0" stop-color="#8a35a6"/>
        <stop offset=".45" stop-color="#5f1a76"/>
        <stop offset="1" stop-color="#3d0a4f"/>
      </radialGradient>
    </defs>
    <rect width="${WIDTH}" height="${HEIGHT}" fill="url(#solution)"/>
    ${ART[art]()}
    <g transform="translate(72 62) scale(1.75) translate(1.7 -4.1)">${mark}</g>
    ${await words({ heading, about, section })}
  </svg>`
  return sharp(Buffer.from(svg))
    .jpeg({ quality: 86, mozjpeg: true, chromaSubsampling: "4:4:4" })
    .toBuffer()
}

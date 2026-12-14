import { Docs } from "@/components/docs"
import { Discord, Forum } from "@/components/join"
import { FORUM, GITHUB, opening, to } from "@/lib/site"

export default function Community({ path }: { path: string }) {
  const link = (title: string, href: string) => (
    <a className="link" href={href} {...opening(href)}>
      {title}
    </a>
  )
  return (
    <Docs path={path} title="Get involved">
      <div className="prose">
        <p>
          Totum is young and its library has gaps. Chemists, physicists,
          teachers, and programmers are all needed, and you do not have to be
          all four.
        </p>
        <h2 id="talk-to-us">Talk to us</h2>
        <p>
          The forum is on GitHub Discussions.{" "}
          {link("Ask for help", `${FORUM}/categories/q-a`)} with a program,{" "}
          {link("show what you made", `${FORUM}/categories/show-and-tell`)}, or{" "}
          {link("say which part of the world", `${FORUM}/categories/ideas`)} you
          want to see written down. Answers stay there for the next person to
          find.
        </p>
        <p>For a quick chat, come to the TinyHumans Discord.</p>
        <div className="flex flex-wrap gap-3">
          <Forum className="h-10 gap-2 px-4 text-base">Open the forum</Forum>
          <Discord variant="outline" className="h-10 gap-2 px-4 text-base">
            Join the Discord
          </Discord>
        </div>
        <h2 id="report-a-mistake">Report a mistake</h2>
        <p>
          If the checker accepts something false, we want to know before anyone
          else relies on it. {link("Open an issue", `${GITHUB}/issues/new`)}{" "}
          with a short program, what you expected, and what happened. The
          playground gives you a link to any program.
        </p>
        <h2 id="add-something">Add something</h2>
        <ul>
          <li>
            <strong>A law or an experiment.</strong> The{" "}
            {link(
              "library lists what is missing",
              to("/library/#what-is-still-missing")
            )}
            . A part goes on the map first, and then it is written.
          </li>
          <li>
            <strong>A better explanation.</strong> Most pages here end with a
            link to its text on GitHub.
          </li>
          <li>
            <strong>The language itself.</strong> Read the{" "}
            {link("decisions", to("/decisions/"))} made so far and the{" "}
            {link("roadmap", to("/roadmap/"))}, then{" "}
            {link("start a discussion", `${FORUM}/categories/ideas`)}.
          </li>
        </ul>
        <p>
          The {link("contributing guide", to("/contributing/"))} has the checks
          to run, and the{" "}
          {link("code of conduct", `${GITHUB}/blob/main/CODE_OF_CONDUCT.md`)}{" "}
          applies everywhere.
        </p>
      </div>
    </Docs>
  )
}

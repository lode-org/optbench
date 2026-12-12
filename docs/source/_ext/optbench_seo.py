"""Titles, descriptions, social tags, and JSON-LD for the public site.

The visible article stays as the sources wrote it. The head title is
``seo_document_title``. The theme templates render that string. This
module does not replace the heading Sphinx puts in the breadcrumb.
"""

from __future__ import annotations

import json
import re
from html import unescape
from pathlib import Path
from urllib.parse import urljoin

SUITE_TITLES = {
    "minimization": "Minimization",
    "saddle-search": "Saddle search",
    "double-ended-saddle-search": "Double-ended saddle search",
    "globalopt": "Global optimization",
    "lowest-eigenvector": "Lowest eigenvector",
    "tsopt": "Transition state optimization",
    "mlopt": "Machine learning optimization",
    "neb": "Nudged elastic band",
    "hTST": "Harmonic transition state theory",
    "accelerated-md": "Accelerated molecular dynamics",
}

_SKIP_HEADINGS = {
    "charts",
    "problems",
    "codes",
    "versions",
    "results",
    "best cost",
    "version history",
    "leaderboard",
    "contact",
    "citation",
    "short of the full set",
    "off the ranked table",
    "not scored",
}

_DESC_LIMIT = 160

_TAG = re.compile(r"<[^>]+>")
_LABELED = re.compile(
    r'<(?:td|th)\b[^>]*\bdata-label="([^"]+)"[^>]*>(.*?)</(?:td|th)>',
    re.IGNORECASE | re.DOTALL,
)
_FACTS = re.compile(r'<ul class="suite-facts">(.*?)</ul>', re.IGNORECASE | re.DOTALL)
_LI = re.compile(r"<li\b[^>]*>(.*?)</li>", re.IGNORECASE | re.DOTALL)
_HEADING = re.compile(r"<h([23])\b[^>]*>(.*?)</h\1>", re.IGNORECASE | re.DOTALL)
_CARD = re.compile(
    r'<a\b[^>]*class="[^"]*\bcode-card\b[^"]*"[^>]*>(.*?)</a>',
    re.IGNORECASE | re.DOTALL,
)
_BOARD_PNG = re.compile(
    r'<img\b[^>]*\bsrc="([^"]*_static/board/[^"]+\.png)"',
    re.IGNORECASE,
)
_HIDDEN = re.compile(
    r"<(script|style|svg|noscript)\b[^>]*>.*?</\1>",
    re.IGNORECASE | re.DOTALL,
)
_BAD_COPY = re.compile(r"https?://|generated/", re.IGNORECASE)

_SEEN: set[str] = set()


def setup(app):
    app.connect("builder-inited", _reset)
    app.connect("html-page-context", _enrich)
    app.connect("build-finished", _canonicalize_index)
    return {"parallel_read_safe": True, "parallel_write_safe": True, "version": "1"}


def _reset(app) -> None:
    _SEEN.clear()


def _plain(value: object) -> str:
    text = _TAG.sub(" ", str(value or ""))
    return " ".join(unescape(text).split())


def _unique(items) -> list[str]:
    found: list[str] = []
    for item in items:
        text = _plain(item)
        if text and text not in found:
            found.append(text)
    return found


def _public_names(items) -> list[str]:
    """Names for a sentence. The placeholder label is not a code name."""
    return [item for item in _unique(items) if item.casefold() != "unknown"]


def _join(names: list[str]) -> str:
    if len(names) == 1:
        return names[0]
    if len(names) == 2:
        return f"{names[0]} and {names[1]}"
    return ", ".join(names[:-1]) + f", and {names[-1]}"


def _first_sentence(text: str) -> str:
    text = " ".join(text.split())
    if not text:
        return ""
    for index, char in enumerate(text):
        if char in ".!?" and (index + 1 == len(text) or text[index + 1] == " "):
            sentence = text[: index + 1]
            if len(sentence) <= 500:
                return sentence
            break
    return ""


def _clip(text: str, limit: int = _DESC_LIMIT) -> str:
    """Keep whole sentences. A longer first sentence ends on a word boundary."""
    text = " ".join(text.split())
    if len(text) <= limit:
        return text
    kept: list[str] = []
    rest = text
    while rest:
        sentence = _first_sentence(rest)
        if not sentence:
            break
        trial = " ".join(kept + [sentence])
        if len(trial) > limit:
            break
        kept.append(sentence)
        rest = rest[len(sentence) :].strip()
    if kept:
        return " ".join(kept)
    room = text[:limit]
    if " " in room:
        room = room.rsplit(" ", 1)[0]
    room = room.rstrip(" ,;:")
    if not room:
        return ""
    if room[-1] not in ".!?":
        if len(room) + 1 <= limit:
            room += "."
        else:
            shorter = room.rsplit(" ", 1)[0].rstrip(" ,;:")
            room = f"{shorter}." if shorter else room
    return room


def _short_title(text: str, limit: int = 140) -> str:
    text = " ".join(text.split())
    if len(text) <= limit:
        return text
    return text[:limit].rsplit(" ", 1)[0].rstrip(",;:")


def _visible(body: str) -> str:
    return _plain(_HIDDEN.sub(" ", body))


def _labeled(body: str, label: str) -> list[str]:
    wanted = label.casefold()
    return [_plain(inner) for name, inner in _LABELED.findall(body) if name.casefold() == wanted]


def _facts(body: str) -> list[str]:
    found: list[str] = []
    for block in _FACTS.findall(body):
        found.extend(_plain(item) for item in _LI.findall(block))
    return found


def _headings(body: str, level: str) -> list[str]:
    want = level.lstrip("Hh")
    found: list[str] = []
    for tag, inner in _HEADING.findall(body):
        if tag != want:
            continue
        text = _plain(inner)
        if text and text.casefold() not in _SKIP_HEADINGS:
            found.append(text)
    return found


def _suite_problems(body: str) -> list[str]:
    found: list[str] = []
    for row in re.findall(r"<tr\b[^>]*>(.*?)</tr>", body, re.IGNORECASE | re.DOTALL):
        labels = {name.casefold(): _plain(inner) for name, inner in _LABELED.findall(row)}
        problem = labels.get("problem", "")
        if not problem:
            continue
        suite = labels.get("suite", "")
        found.append(f"{problem} ({suite})" if suite else problem)
    return found


def _suite_title(slug: str) -> str:
    return SUITE_TITLES.get(slug, slug.replace("-", " "))


def _parent_title(parents) -> str:
    if not parents:
        return ""
    last = parents[-1]
    if isinstance(last, dict):
        return _plain(last.get("title") or "")
    return _plain(getattr(last, "title", "") or "")


def _count_word(count: int, noun: str) -> str:
    return noun if count == 1 else f"{noun}s"


def _catalog(names: list[str], listed_prefix: str, noun: str, counted: str) -> str:
    """Name up to three items. A longer list is a count, not an 'and N more' tail."""
    names = _unique(names)
    listed = [item for item in names if item.casefold() != "unknown"]
    if not names:
        return ""
    if listed and len(listed) == len(names) and len(listed) <= 3:
        sentence = f"{listed_prefix}{_join(listed)}."
        if len(sentence) <= _DESC_LIMIT:
            return sentence
    sentence = counted.format(count=len(names), word=_count_word(len(names), noun))
    if not sentence.endswith("."):
        sentence += "."
    if len(sentence) <= _DESC_LIMIT:
        return sentence
    return ""


def _join_sentences(*parts: str) -> str:
    kept: list[str] = []
    for part in parts:
        part = " ".join((part or "").split())
        if not part:
            continue
        trial = " ".join(kept + [part])
        if len(trial) <= _DESC_LIMIT:
            kept.append(part)
        elif not kept:
            kept.append(_clip(part))
    return " ".join(kept)


def _safe_sentence(text: str) -> str:
    sentence = _first_sentence(text)
    if not sentence or not sentence[0].isupper():
        return ""
    if _BAD_COPY.search(sentence) or "\u2013" in sentence or "\u2014" in sentence:
        return ""
    if len(sentence) > _DESC_LIMIT:
        sentence = _clip(sentence)
    if not sentence or not sentence[0].isupper() or _BAD_COPY.search(sentence):
        return ""
    return sentence


def page_copy(pagename: str, heading: str, body: str, parents=None) -> tuple[str, str]:
    """Descriptive title (without the site suffix) and meta description."""
    problems = _unique(_facts(body) or _labeled(body, "Problem") or _headings(body, "h3") or _headings(body, "h2"))
    codes = _unique(_labeled(body, "Code") or _CARD.findall(body))
    visible = _visible(body)
    parts = pagename.split("/")

    if pagename in {"index", ""}:
        title = "OptBench scores for geometry optimizers, saddle searches, and global optimization"
        description = "OptBench scores geometry optimizers, saddle searches, and global optimization."
        return title, description

    if len(parts) == 3 and parts[:2] == ["generated", "suites"]:
        suite = heading or _suite_title(parts[2])
        shown = _public_names(problems)[:3]
        named = _join(shown) if shown else ""
        title = _short_title(f"{suite} suite: {named}" if named else f"{suite} suite")
        compares = _catalog(
            problems,
            f"{suite} on OptBench compares ",
            "problem",
            f"{suite} on OptBench compares {{count}} {{word}}.",
        )
        if not compares:
            compares = f"{suite} on OptBench."
        codes_sentence = _catalog(
            codes,
            "Codes compared: ",
            "code",
            "It compares {count} {word}.",
        )
        return title, _join_sentences(compares, codes_sentence)

    if len(parts) == 4 and parts[:2] == ["generated", "suites"]:
        suite = _parent_title(parents) or _suite_title(parts[2])
        name = heading or parts[3]
        title = _short_title(f"{suite}: {name}")
        lead = f"{name} in the {suite} suite on OptBench."
        codes_sentence = _catalog(
            codes,
            "Codes compared: ",
            "code",
            "It compares {count} {word}.",
        )
        return title, _join_sentences(lead, codes_sentence)

    if len(parts) == 3 and parts[:2] == ["generated", "codes"]:
        name = heading or parts[2]
        if name.casefold() == "unknown":
            title = "Archived rows with no code name"
            lead = "Archived rows with no code name."
        else:
            title = f"{name} on OptBench"
            lead = f"{name} results on OptBench."
        ranked = _unique(_suite_problems(body) or problems)
        count = len(ranked)
        if name.casefold() != "unknown" and not ranked:
            lead = f"{name} has no ranked row on OptBench."
        problems_sentence = f"It lists {count} {_count_word(count, 'problem')}." if count else ""
        return title, _join_sentences(lead, problems_sentence)

    specials = {
        "board": (
            "Lowest cost on every OptBench problem",
            "The lowest cost on every OptBench problem that has a ranked row.",
        ),
        "codes": (
            "Codes compared on OptBench",
            "Each code compared on OptBench has its own page.",
        ),
        "methodology": (
            "PAR-2, success rate, and archived scores",
            "PAR-2, the success rate, and archived scores are defined here.",
        ),
        "archive": (
            "2014 OptBench archive scores",
            "Scores kept from the 2014 OptBench archive.",
        ),
        "run": (
            "Run an OptBench score from a clone",
            "Run one OptBench score from a clone of the repository.",
        ),
        "tutorial": (
            "Tutorial: two ASE optimizers on 100 Lennard-Jones 38 starts",
            "This tutorial runs two ASE optimizers on the first 100 Lennard-Jones 38 starts.",
        ),
        "changelog": (
            "OptBench changelog",
            "Changes to the OptBench benchmark and the public site.",
        ),
        "search": (
            "Search",
            "Search the OptBench benchmark pages.",
        ),
        "genindex": (
            "Index",
            "Index of the OptBench benchmark pages.",
        ),
    }
    if pagename in specials:
        title, description = specials[pagename]
        return _short_title(title), _clip(description)

    title = _short_title(heading or pagename)
    description = _safe_sentence(visible) or f"{title} on OptBench."
    if heading and heading not in description:
        description = _join_sentences(f"{heading}.", description)
    return title, _clip(description)


def _disambiguate(description: str, heading: str) -> str:
    text = _clip(description)
    if text in _SEEN:
        label = _plain(heading)
        if label and label not in text:
            prefixed = _clip(f"{label}. {text}")
            if prefixed not in _SEEN and not prefixed.lower().startswith("page "):
                text = prefixed
        if text in _SEEN and label:
            titled = _clip(f"{label} on OptBench.")
            if titled not in _SEEN:
                text = titled
    _SEEN.add(text)
    return text


def _image(app, context, body: str) -> str:
    base = str(app.config.html_baseurl or "").strip()
    if not base:
        return ""
    pageurl = str(context.get("pageurl") or base)
    board = Path(app.confdir) / "_static" / "board"
    for match in _BOARD_PNG.finditer(body):
        src = match.group(1)
        if (board / Path(src).name).is_file():
            return urljoin(pageurl, src)
    preferred = board / "minimization-lj38-profile.png"
    chosen = preferred if preferred.is_file() else next(iter(sorted(board.glob("*.png"))), None)
    if chosen is None:
        return ""
    return base.rstrip("/") + "/_static/board/" + chosen.name


def _jsonld(app) -> str:
    base = str(app.config.html_baseurl or "").strip()
    if not base:
        return ""
    root = base.rstrip("/") + "/"
    payload = {
        "@context": "https://schema.org",
        "@graph": [
            {
                "@type": "Dataset",
                "@id": root + "board.html#dataset",
                "name": "OptBench benchmark board",
                "description": "The lowest cost on every OptBench problem that has a ranked row.",
                "url": root + "board.html",
                "creator": {"@type": "Person", "name": "Rohit Goswami"},
                "license": "https://spdx.org/licenses/MIT.html",
                "isAccessibleForFree": True,
            },
            {
                "@type": "SoftwareSourceCode",
                "@id": "https://github.com/lode-org/optbench#code",
                "name": "OptBench",
                "codeRepository": "https://github.com/lode-org/optbench",
                "url": root,
                "programmingLanguage": "Python",
                "license": "https://spdx.org/licenses/MIT.html",
                "author": {"@type": "Person", "name": "Rohit Goswami"},
            },
        ],
    }
    text = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    return text.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def _enrich(app, pagename, templatename, context, doctree) -> None:
    if getattr(app.builder, "format", "") != "html":
        return
    body = str(context.get("body") or "")
    heading = _plain(context.get("title") or "")
    descriptive, description = page_copy(pagename, heading, body, context.get("parents"))
    description = _disambiguate(description, heading)
    site = _plain(context.get("docstitle") or "") or "OptBench"
    if pagename == app.config.root_doc or descriptive.casefold().endswith(site.casefold()):
        full = descriptive
    else:
        full = f"{descriptive} - {site}"
    context["seo_document_title"] = full
    meta = context.get("meta")
    copied = dict(meta) if isinstance(meta, dict) else {}
    copied["description"] = description
    image = _image(app, context, body)
    if image:
        copied["cover"] = image
    context["meta"] = copied
    context["seo_jsonld"] = _jsonld(app)
    base = str(app.config.html_baseurl or "").strip()
    if pagename == app.config.root_doc and base:
        context["pageurl"] = base.rstrip("/") + "/"


def _canonicalize_index(app, exception) -> None:
    if exception is not None or getattr(app.builder, "format", "") != "html":
        return
    base = str(app.config.html_baseurl or "").strip()
    if not base:
        return
    filename = str(getattr(app.config, "sitemap_filename", "") or "sitemap.xml")
    path = Path(app.outdir) / filename
    if not path.is_file():
        return
    root = base.rstrip("/") + "/"
    text = path.read_text(encoding="utf-8")
    path.write_text(text.replace(root + "index.html", root), encoding="utf-8")

#!/usr/bin/env python3
"""Check relative Markdown links and heading anchors in the project docs."""

from __future__ import annotations

import html
import re
import sys
import unicodedata
from pathlib import Path
from urllib.parse import unquote, urlsplit


ROOT = Path(__file__).resolve().parents[1]
INLINE_LINK = re.compile(r"!?\[[^\]]*\]\((<[^>]*>|[^)\s]+)")
REFERENCE_DEFINITION = re.compile(r"^\s{0,3}\[[^\]]+\]:\s*(<[^>]*>|\S+)")
FENCE = re.compile(r"^\s{0,3}(`{3,}|~{3,})")
CODE_SPAN = re.compile(r"(`+).*?\1")
HEADING = re.compile(r"^\s{0,3}#{1,6}\s+(.+?)\s*#*\s*$")
SETEXT = re.compile(r"^\s{0,3}(=+|-+)\s*$")
HTML_ID = re.compile(r"\b(?:id|name)\s*=\s*(['\"])(.*?)\1", re.IGNORECASE)
HTML_TAG = re.compile(r"<[^>]+>")
INLINE_LINK_LABEL = re.compile(r"!?\[([^\]]*)\]\([^)]*\)")


def _markdown_files(root: Path) -> list[Path]:
    return [root / "README.md", *sorted((root / "docs").rglob("*.md"))]


def _link_destinations(text: str):
    fence_char: str | None = None
    fence_size = 0
    for line_number, line in enumerate(text.splitlines(), start=1):
        fence = FENCE.match(line)
        if fence_char is not None:
            if fence and fence.group(1)[0] == fence_char and len(fence.group(1)) >= fence_size:
                fence_char = None
            continue
        if fence:
            fence_char = fence.group(1)[0]
            fence_size = len(fence.group(1))
            continue
        definition = REFERENCE_DEFINITION.match(line)
        if definition:
            yield line_number, definition.group(1)
            continue
        code_spans = [(match.start(), match.end()) for match in CODE_SPAN.finditer(line)]
        for match in INLINE_LINK.finditer(line):
            if any(start <= match.start() < end for start, end in code_spans):
                continue
            yield line_number, match.group(1)


def _heading_anchors(text: str) -> set[str]:
    anchors: set[str] = set()
    slug_counts: dict[str, int] = {}
    previous_line = ""
    fence_char: str | None = None
    fence_size = 0
    for line in text.splitlines():
        fence = FENCE.match(line)
        if fence_char is not None:
            if fence and fence.group(1)[0] == fence_char and len(fence.group(1)) >= fence_size:
                fence_char = None
            previous_line = ""
            continue
        if fence:
            fence_char = fence.group(1)[0]
            fence_size = len(fence.group(1))
            previous_line = ""
            continue
        for explicit in HTML_ID.finditer(line):
            anchors.add(html.unescape(explicit.group(2)))
        heading = HEADING.match(line)
        title = heading.group(1) if heading else None
        if title is None and SETEXT.match(line) and previous_line.strip():
            title = previous_line.strip()
        if title:
            title = html.unescape(HTML_TAG.sub("", INLINE_LINK_LABEL.sub(r"\1", title)))
            title = title.replace("`", "")
            slug = "".join(
                char.lower()
                for char in title
                if unicodedata.category(char)[0] not in {"P", "S"}
                or char in "-_"
            )
            slug = re.sub(r"\s+", "-", slug).strip("-")
            ordinal = slug_counts.get(slug, 0)
            slug_counts[slug] = ordinal + 1
            anchors.add(slug if ordinal == 0 else f"{slug}-{ordinal}")
        previous_line = line
    return anchors


def check_doc_links(root: Path = ROOT) -> list[str]:
    root = root.resolve()
    errors: list[str] = []
    anchor_cache: dict[Path, set[str]] = {}
    for source in _markdown_files(root):
        if not source.is_file():
            errors.append(f"{source.relative_to(root)}: Markdown file is missing")
            continue
        source_text = source.read_text(encoding="utf-8")
        for line_number, destination in _link_destinations(source_text):
            destination = destination[1:-1] if destination.startswith("<") and destination.endswith(">") else destination
            parts = urlsplit(html.unescape(destination))
            if parts.scheme or parts.netloc or parts.path.startswith("//"):
                continue
            decoded_path = unquote(parts.path)
            if not decoded_path:
                target = source
            elif decoded_path.startswith("/"):
                target = root / decoded_path.lstrip("/")
            else:
                target = source.parent / decoded_path
            target = target.resolve()
            try:
                target.relative_to(root)
            except ValueError:
                errors.append(f"{source.relative_to(root)}:{line_number}: link escapes the repository: {destination}")
                continue
            if not target.exists():
                errors.append(f"{source.relative_to(root)}:{line_number}: missing target: {destination}")
                continue
            if parts.fragment and target.is_file() and target.suffix.lower() == ".md":
                if target not in anchor_cache:
                    anchor_cache[target] = _heading_anchors(target.read_text(encoding="utf-8"))
                fragment = unquote(parts.fragment)
                if fragment not in anchor_cache[target]:
                    errors.append(f"{source.relative_to(root)}:{line_number}: missing anchor #{fragment} in {target.relative_to(root)}")
    return errors


def main() -> int:
    errors = check_doc_links()
    if errors:
        print("Broken documentation links:", file=sys.stderr)
        for error in errors:
            print(error, file=sys.stderr)
        return 1
    print("All relative Markdown links and anchors resolve.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Article colors for report chrome and the public saved demo.

Protein/alignment symbols, categorical gene tracks, reference score ramps and
embedded evidence are independent of the interface colors.
"""

import json
import re


# Color roles from the manuscript figure palette. Saturated colors below are
# reserved for controls, text and borders with a readable contrast.
INK = "#253742"
MUTED = "#66767B"
RULE = "#D2DCDD"
PLUM = "#7C5B85"
PLUM_LIGHT = "#EDE5EF"
TEAL_LIGHT = "#DDE7E3"
ROSE_LIGHT = "#F2E4E5"
GOLD_LIGHT = "#F2E8CA"
NEUTRAL = "#A5B1B5"
PAPER = "#F3F5F5"

# Only the appearance colors used by current/archived report styles are listed.
# Existing status colors for exclusions, warnings and retained models stay distinct.
_GROUPS = {
    INK: """
        203044 233648 233a3e 243447 253648 253c41 213a3d 294145 183b3c
        263c50 42596c 2c3e50 24343d
    """,
    MUTED: """
        5a6b7b 637387 637487 64777a 435b60 546477 52656a 617675 657b7a
        687b7d 556969 52708c 52687a 5c7471 5d7870 55716a
    """,
    RULE: """
        d5dee8 dce3eb dce4ec d8e4e1 d9e3e0 dde6e4 dce5e1 d5e0dc c5cfdb
        c7d2dd cfdce6 d9e0e8 b9c5d4 e3e8ef e7ecf2 e8edf2 ccd8e3
        cbd8d8 dce6e5 ccdcd9 e3e9ef bec7d0 cedbd8
    """,
    PLUM: """
        245d9c 285d89 285f8a 216c69 345082 385eb0 125d64 1d686b 156b70
        146b91 729ac0 8eb4d3 7799b6 90aec7
    """,
    "#65446E": "204d73",
    PLUM_LIGHT: """
        eaf3fd edf5ff edf3f8 e4ecf6 e0e9fc eef2f9 f0f5fa
    """,
    TEAL_LIGHT: """
        e4edeb dfe8e7 eff3f2 e7edeb e9f0f0 e3f1ed e4f0df edf4ed
        e1f3e9 dff0e8 edf5f3 f0f6f4 dceee8 ccded7
    """,
    ROSE_LIGHT: "f9e6eb f9e1de f8dfdf ffefeb",
    GOLD_LIGHT: "fbefcd fff5dc fff0ce fff0cf fff1d4 fff5e4 fbf0d8 fff3de f4ecd4 fbefd5 fff5df",
    PAPER: """
        f7f9fc f5f7fa f4f7f6 f7f8fb f3f6f5 f5f8f7 f8fafc
        f4f7fb fafcfe f4f7fa f7faf9 fcfefd f9fbfa f4f9f7 f1f5f9
        edf0f3 eef1f6 ecf1ef edf1ef edf3f1 e2eafa eef4f3
    """,
    NEUTRAL: "aabacb 89929a 81909f 9cb2b2",
}
CSS_COLORS = {
    "#" + old: new for new, olds in _GROUPS.items() for old in olds.split()
}
HEX_COLOR = re.compile(r"#[0-9a-f]{6}(?![0-9a-f])", re.I)
STYLE_OR_SCRIPT = re.compile(
    r"(<(?P<tag>style|script)\b[^>]*>)(?P<body>.*?)(</(?P=tag)\s*>)", re.I | re.S
)
STYLE_ATTRIBUTE = re.compile(r"(\sstyle\s*=\s*)(['\"])(.*?)\2", re.I | re.S)
OPEN_TAG = re.compile(r"<[A-Za-z][^<>]*>")


def recolor_css(css):
    """Recolor recognized stylesheet colors; retain all selectors and declarations."""
    return HEX_COLOR.sub(lambda m: CSS_COLORS.get(m[0].lower(), m[0]), css)


def recolor_html(html):
    """Recolor authored styles without rewriting data or scripts."""
    def tag(m):
        body = m["body"] if m["tag"].lower() == "script" else recolor_css(m["body"])
        return m[1] + body + m[4]

    def attributes(section):
        return OPEN_TAG.sub(lambda tag: STYLE_ATTRIBUTE.sub(
            lambda m: m[1] + m[2] + recolor_css(m[3]) + m[2], tag[0]
        ), section)

    parts = []
    end = 0
    for match in STYLE_OR_SCRIPT.finditer(html):
        parts.extend((attributes(html[end:match.start()]), tag(match)))
        end = match.end()
    parts.append(attributes(html[end:]))
    return "".join(parts)


def legacy_demo_script():
    """Emit the same mapping for already compressed, read-only reports."""
    return (
        "'use strict';\nconst bgcvArticleColors=" + json.dumps(CSS_COLORS, sort_keys=True) + ";\n"
        r"""function bgcvArticleStyles(html) {
  const css = text => text.replace(/#[0-9a-f]{6}(?![0-9a-f])/gi,
    color => bgcvArticleColors[color.toLowerCase()] || color);
  const attributes = text => text.replace(/<[A-Za-z][^<>]*>/g,
    tag => tag.replace(/(\sstyle\s*=\s*)(['"])(.*?)\2/gis,
      (_, prefix, quote, value) => prefix + quote + css(value) + quote));
  let offset = 0;
  const parts = [];
  for (const match of html.matchAll(/(<(style|script)\b[^>]*>)(.*?)(<\/\2\s*>)/gis)) {
    parts.push(attributes(html.slice(offset, match.index)), match[1],
      match[2].toLowerCase() === 'style' ? css(match[3]) : match[3], match[4]);
    offset = match.index + match[0].length;
  }
  parts.push(attributes(html.slice(offset)));
  return parts.join('');
}
"""
    )

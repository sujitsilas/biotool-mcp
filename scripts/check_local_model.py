"""Check compact tool choices against an already running local chat model.

Only synthetic requests and public tool definitions are sent to 127.0.0.1.
No proposed tool call is executed. Exit 0 for all correct, 1 for mismatches,
or 2 for an unavailable or incompatible endpoint.
"""

from __future__ import annotations

import argparse
import asyncio
import json
import re
import sys

import requests
from jsonschema import ValidationError, validate

from cellmcp.compact import INSTRUCTIONS
from cellmcp.config import CONFIG
from cellmcp.server import build_server

CASES = [
    ("open_project", "Open a project named demo for human samples.",
     {"name": "demo", "organism": "human"}),
    ("inspect_data", "Check the types and missing counts of the columns in table art_input.",
     {"source": "art_input"}),
    ("volcano_enrichment",
     "Plot a volcano with separate up and down pathway enrichment using toy.gmt. "
     "Full DE table art_de has gene, lfc and padj. Positive lfc means treated over control.",
     {"source": "art_de", "test": "treated", "reference": "control", "library": "toy.gmt"}),
    ("plot", "Make a plain volcano without enrichment from art_stats. Use mean_difference "
     "for effect and padj for adjusted P.",
     {"source": "art_stats", "kind": "volcano", "x": "mean_difference", "y": "padj"}),
    ("kmeans_heatmap", "Make a heatmap of normalized gene means in art_means. Cluster the "
     "genes into 3 groups by k-means. Show columns early, middle, late in that order.",
     {"source": "art_means", "k": 3, "columns": ["early", "middle", "late"]}),
    ("split_umap", "Show the existing UMAP in art_cells split by condition. Color by cell_type.",
     {"source": "art_cells", "split_by": "condition", "color": "cell_type"}),
    ("cite", "Preview the bundled methods references without writing any files.",
     {"source": "methods", "dry_run": True}),
    ("export_project", "Save a draft methods section for the completed analyses.",
     {"kind": "methods"}),
]


def compact_tools() -> list[dict]:
    """Get the real offline catalog, independent of the user's configured profile."""
    previous = CONFIG.profile, CONFIG.offline
    try:
        CONFIG.offline = True
        tools = asyncio.run(build_server("compact").list_tools())
    finally:
        CONFIG.profile, CONFIG.offline = previous
    return [{"type": "function", "function": {"name": t.name, "description": t.description,
                                              "parameters": t.input_schema}} for t in tools]


def mismatch(response, name, expected, schemas) -> str:
    """Treat the reply as untrusted data. Never print free text or argument values."""
    try:
        calls = response["choices"][0]["message"].get("tool_calls")
        if not isinstance(calls, list) or len(calls) != 1:
            return "expected one tool call"
        call = calls[0]["function"]
        actual = call["name"]
        if actual != name:
            return f"selected {actual}" if actual in schemas else "selected an unknown tool"
        args = call["arguments"]
        if isinstance(args, str):
            args = json.loads(args)
        validate(args, {**schemas[name], "additionalProperties": False})
    except (KeyError, IndexError, AttributeError, TypeError, ValueError, ValidationError):
        return "invalid tool call or argument schema"
    wrong = [k for k, value in expected.items() if args.get(k) != value]
    if args.get("dry_run") and "dry_run" not in expected:
        wrong.append("dry_run")
    return "check " + ", ".join(wrong) if wrong else ""


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", required=True, help="Model ID served locally")
    parser.add_argument("--port", type=int, default=1234, help="Loopback port (default 1234)")
    args = parser.parse_args(argv)
    if not 1 <= args.port <= 65535:
        parser.error("Provide a port from 1 to 65535.")
    if not all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._:@+-]*", part) for part in args.model.split("/")):
        parser.error("Use a served model ID such as provider/model. Avoid paths or URLs.")
    endpoint = f"http://127.0.0.1:{args.port}/v1/chat/completions"
    tools = compact_tools()
    schemas = {t["function"]["name"]: t["function"]["parameters"] for t in tools}
    passed = 0
    with requests.Session() as client:
        client.trust_env = False  # No environment proxies or .netrc credentials.
        for name, prompt, expected in CASES:
            context = "" if name == "open_project" else "The demo project is open. "
            messages = [
                {"role": "system", "content": INSTRUCTIONS + "\nChoose one next tool call."},
                {"role": "user", "content": context + prompt},
            ]
            payload = {"model": args.model, "messages": messages, "tools": tools,
                       "tool_choice": "auto", "temperature": 0, "max_tokens": 1024}
            try:
                reply = client.post(endpoint, json=payload, allow_redirects=False, timeout=(3, 90))
                if reply.status_code != 200:
                    print(f"Stopped at {name}. HTTP {reply.status_code}.", file=sys.stderr)
                    return 2
                reason = mismatch(reply.json(), name, expected, schemas)
            except (requests.RequestException, ValueError):
                print(f"Cannot read the local chat response for {name}. Check the port and model.",
                      file=sys.stderr)
                return 2
            print(f"FAIL {name} — {reason}" if reason else f"PASS {name}", flush=True)
            passed += not reason
    print(f"{passed}/{len(CASES)} correct. No tools executed.")
    return int(passed != len(CASES))


if __name__ == "__main__":
    raise SystemExit(main())

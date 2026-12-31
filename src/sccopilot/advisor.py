"""Optional second opinion from Claude.

Only the cluster summary leaves the machine: gene names, shares, scores and labels. No cell
is sent. The review works the same without this module.
"""

from __future__ import annotations

import json
from importlib.metadata import version

from pydantic import BaseModel

MODEL = "claude-opus-5-6"

SYSTEM = (
    "You review cell type labels for a researcher. You see a text summary of one single-cell dataset: "
    "for each cluster its label, the genes that stand out, the share of cells that express them inside the "
    "cluster and in the highest other cluster, and marker scores for candidate types. Point out labels that "
    "the genes do not support, names that are more specific than the genes allow, and genes to check by eye. "
    "Name genes from the summary only. Write one or two short sentences per note, and skip every cluster "
    "where you agree with the label."
)


class Note(BaseModel):
    cluster: str
    advice: str


class Review(BaseModel):
    summary: str
    notes: list[Note]


def review(summary: dict) -> dict:
    """Return {"summary": str, "notes": [...]} or raise RuntimeError with a plain message."""
    try:
        import anthropic
    except ImportError as e:
        raise RuntimeError("Install the optional extra: pip install 'single-cell-copilot[advisor]'.") from e
    if tuple(int(x) for x in version("anthropic").split(".")[:2]) < (0, 108):
        raise RuntimeError("The anthropic package is too old. Run: pip install -U 'anthropic>=0.108'.")

    try:
        response = anthropic.Anthropic(timeout=120, max_retries=1).beta.messages.parse(
            model=MODEL,
            max_tokens=16000,
            betas=["server-side-fallback-2026-07-01"],
            fallbacks="default",
            system=SYSTEM,
            messages=[{"role": "user", "content": json.dumps(summary, indent=1)}],
            output_format=Review,
        )
    except anthropic.AuthenticationError as e:
        raise RuntimeError("Claude rejected the credentials. Run `ant auth login` or set ANTHROPIC_API_KEY.") from e
    except anthropic.APIConnectionError as e:
        raise RuntimeError("Could not reach the Claude API. Check the network connection.") from e
    except anthropic.APIStatusError as e:
        raise RuntimeError(f"The Claude API returned an error ({e.status_code}).") from e
    except ValueError as e:  # the answer did not match the schema, e.g. stop reason schema_enforcement_failed
        raise RuntimeError("Claude gave no usable review. Try again.") from e
    except TypeError as e:
        if "Could not resolve authentication method" not in str(e):
            raise
        raise RuntimeError("No Claude credentials found. Run `ant auth login` or set ANTHROPIC_API_KEY.") from e
    if response.stop_reason != "end_turn" or response.parsed_output is None:
        raise RuntimeError(f"Claude gave no usable review (stop reason: {response.stop_reason}).")
    return response.parsed_output.model_dump()

#!/usr/bin/env python3
"""Policy helpers for origin standardization.

This module intentionally does not force tRNA-Phe to position 2.  Callers must
provide an independently circular-supported record and inspect every feature
before applying a circular permutation.  Partial/unresolved records return a
no-rotation decision.  It is a policy layer, not a reannotation program.
"""
from dataclasses import dataclass

@dataclass
class OriginDecision:
    action: str
    reason: str
    rotation_offset: int = 0

def choose_origin(*, circular_supported: bool, trnf_start: int|None,
                  features_containing_base1: list[str],
                  features_crossing_origin: list[str]) -> OriginDecision:
    if not circular_supported:
        return OriginDecision("NO_ROTATION", "partial or topology-unresolved record")
    if trnf_start == 1:
        return OriginDecision("PRESERVE", "tRNA-Phe already begins at base 1")
    if trnf_start == 2 and not features_containing_base1 and not features_crossing_origin:
        return OriginDecision("ROTATE_LEFT_ONE", "safe one-base circular permutation")
    return OriginDecision(
        "PRESERVE_EXCEPTION",
        "an overlapping/crossing feature prevents a clean tRNA-Phe origin; preserve complete annotation",
    )

if __name__ == "__main__":
    print("Origin policy loaded: no universal tRNA-Phe position-2 rule.")

# Phase 08 — Matched Molecular Pair (MMP) Analysis
## Phase Log

**Status:** ✅ Complete
**Started:** —

---

## Log

### 2026-03-25 — Implementation plan written
- Build complete. maxCuts=1 yields 0 MMPs (structurally diverse set — expected).
- maxCuts=2 yields 2 real MMPs:
  - adagrasib vs divarasib: delta_pic50=+2.34 (warhead + back-pocket swap)
  - sotorasib vs divarasib: delta_pic50=+1.80 (pyridine vs aminopyrimidine biaryl)
- Self-pair filter added post-run
- Pushed to https://github.com/Kubanjaze/mmp-analysis

### 2026-03-26 — Documentation update
- Added "Key Concepts" section to implementation.md (6 bullet points covering MMPs, rdMMPA fragmentation, context-key matching, SMIRKS notation, maxCuts parameter, signed delta convention)

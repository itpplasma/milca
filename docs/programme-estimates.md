# Programme estimates

These are planning scenarios, not measured productivity or delivery
commitments.

| Component | Size estimate |
|---|---|
| Mature application | 200–350 kSLOC |
| Sum of subsystem ranges | 220–410 kSLOC |
| Reusable library stack | 450–800 kSLOC |
| Tests, examples and oracles | 300–700 kSLOC |
| Generated code | up to millions of lines |

The application total and the sum of subsystem ranges disagree, so the
estimates are revisited as scope settles. Generated code removes handwritten
mathematical duplication but has its own compilation, binary-size, testing,
provenance and audit costs, which are tracked separately. Verified physics
coverage and maintenance burden matter more than line count.

| Scenario | Estimate |
|---|---|
| Conventional development | 80–150 expert person-years over 10–15 calendar years |
| AI-assisted, 2–4 scientific leads: teaching platform | 3–6 months |
| AI-assisted: DK/moment research | 1–1.5 years |
| AI-assisted: GK/FK multiphysics platform | 2–3 years |
| AI-assisted: most of the long-range envelope | 3–5 years |

These numbers are unvalidated hypotheses. Source-production speed implies
neither scientific readiness nor a rigorous result. Estimates are revised from
measured milestone effort, independent validation, certificate closure,
representative runtime and memory, and real-device evidence. One shared set of
mathematical interfaces is designed centrally, and parallel work fills bounded
leaves of it.

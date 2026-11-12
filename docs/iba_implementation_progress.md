# IBA implementation ledger

Plan in [iba_implementation_plan.md](iba_implementation_plan.md).

- The workspace has no Git repository. The pre-change BA snapshot and this ledger supply the execution checkpoints.
- BA and IBA share the search loop. The inertia and mutation callbacks change proposals before their single evaluation. The runner saves IBA through the existing schema and report.
- Task 1 complete. All 47 BA tests passed after extraction. Three pre-change BA runs reproduced exactly at checkpoints 6, 12, and 13, including selected masks, score components, and numerical history.
- Task 2 complete. Twelve tests failed before IBA validation and the schedule existed. All 66 config and schedule tests passed after implementation.
- Task 3 complete. Eleven operator tests failed against the IBA stub, then all 67 BA/IBA tests passed. Tests cover matching draws with both changes off, partial-sweep inertia, both proposal branches, archive updates after rejection, and recovery from invalid initialization.

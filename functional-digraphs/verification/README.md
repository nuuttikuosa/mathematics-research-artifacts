# Verification records

`code-checks.json` records twelve bounded tasks run in isolated Python
interpreters. The archived task contains six separate checks. Every task
passed; each record identifies its exact tested source hash and Python
version. `numerical-results/` contains the generated reference records.

The manuscript build, source and PDF-layout records describe separate checks
of the delivered documents. These finite tests and rendering checks do not
prove an asymptotic bound, establish historical priority, or replace the
mathematical arguments in the manuscripts.

Ordinary reruns write to ignored `code/results/` and `build/` folders. They
do not overwrite the frozen reference records in this directory.

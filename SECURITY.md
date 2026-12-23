# Security Policy

## Supported versions

Security fixes land on `main` and go out with the next `vX.Y.Z` tag. Please
update to the newest tag before you report a problem that `CHANGELOG.md`
already lists as fixed.

## Reporting a vulnerability

Please do not open a public GitHub issue for a vulnerability that is not fixed.
Write to the maintainer, Rohit Goswami, at `rgoswami@ieee.org` and include:

- the affected tag or commit;
- the steps that show the problem, or a minimal example;
- the effect you observed and, if you have one, a proposed fix.

A report is answered within two working days and gets a first assessment within
five working days.

## Scope

In scope are problem, template, result and archive files that make the
`optbench` command run a program they do not name, or write to a path outside
the run directory and the output the caller named. The scripts below `codes/`
that download and build other programs are in scope too, and so is a script on
the public site.

Out of scope are the optimization programs themselves. A template starts the
program it names, so read a template from another person before you run it.

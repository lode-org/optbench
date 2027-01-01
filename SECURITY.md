# Security policy

## Supported versions

Security fixes land on `main` and go out with the next `vX.Y.Z` tag. Please
update to the newest tag before you report a problem that `CHANGELOG.md`
already lists as fixed.

## Reporting a vulnerability

Keep unpatched vulnerabilities off the public GitHub issue tracker.
Write to the maintainer, Rohit Goswami, at `rgoswami@ieee.org` and include:

- the affected tag or commit;
- the steps that show the problem, or a minimal example;
- the effect you observed and, if you have one, a proposed fix.

The maintainer answers each vulnerability report within two working days and gives a first assessment within
five working days.

## Scope

In scope are problem, template, result, and archive files that cause the
`optbench` command to run an unlisted program or write outside
the run directory and the caller's chosen output path. The scripts below `codes/`
that download and build other programs are in scope too, and so is a script on
the public site.

Out of scope are the optimization programs themselves. A template starts the
program it names, so read a template from another person before you run it.

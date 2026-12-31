# One reader for eOn geometry files

Ten OptBench readers of eOn geometry files now use the readcon package.
Installing OptBench adds readcon 0.28.0 or newer.
Benchmark inputs keep their positions, fixed atoms and cell lengths.
Archived files that label their rows "Coordinates" still load.
A file with more than one component now gives all of its atoms.
A damaged file now raises an error where some readers returned numbers.
The molecular install in the run guide leaves plain readcon out.
Its pinned readcon-chemfiles provides the same module.

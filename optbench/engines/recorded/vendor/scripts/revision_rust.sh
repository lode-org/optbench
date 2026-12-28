#!/usr/bin/env bash
# The Rust toolchain of a revision campaign: the compiler rustup selects, a
# registry of the campaign and no extra compiler flags, as in the pixi build
# task of GPRidge. The build and the validation of a revision source this file.
# Cargo then finds the static libraries of the build up to date and the suites
# link the library under test. A second compiler would replace some of these
# libraries, and one program cannot link the standard libraries of two.
#
# usage: source revision_rust.sh CARGO_HOME
export PATH="${HOME}/.cargo/bin:${PATH}"
export CARGO_HOME=$1
export CARGO_ENCODED_RUSTFLAGS=
mkdir -p "$CARGO_HOME"

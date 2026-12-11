# MESSI manuscript figures: data/raw -> data/processed -> results/figures (see README.md).
#   make all       processing + figures   (scripts/run_all.sh)
#   make figures   figures only, from existing data/processed
SHELL := bash
.PHONY: all figures
all:
	bash scripts/run_all.sh
figures:
	bash scripts/run_all.sh figures

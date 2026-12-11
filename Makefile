# MESSI manuscript figures: data/raw -> data/processed -> results/figures (see README.md).
#   make all        processing + figures   (scripts/run_all.sh)
#   make figures    figures only, from existing data/processed
#   make clean      remove generated tables, figures and logs (data/processed, results, logs); keeps data/cache
#   make rebuild    make clean, then make all
#   make distclean  make clean and also remove data/cache (the known-gene permutation null is then recomputed)
SHELL := bash
.PHONY: all figures clean rebuild distclean
all:
	bash scripts/run_all.sh
figures:
	bash scripts/run_all.sh figures
clean:
	find data/processed -mindepth 1 ! -name .gitkeep -delete
	rm -rf results logs
rebuild: clean
	$(MAKE) all
distclean: clean
	rm -rf data/cache

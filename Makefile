# Everything here runs offline with a C compiler and Python 3.9+ (standard library only).
#
#   make check        all quick checks (under a minute)
#   make long         the slower runs: catalogue to width 26, the random-tree simulation, wider brute force
#   make certificates regenerate the certificates with vscan (they are also committed)
#   make clean

CC      ?= cc
CFLAGS  ?= -O2 -Wall
PY      ?= python3 -I -B
BUILD   := build
CERTS   := certificates

TOOLS := $(BUILD)/vscan $(BUILD)/kuca_pairs $(BUILD)/catalogue $(BUILD)/threedot

.PHONY: check long certificates clean
.PHONY: check-certificates check-kuca check-v45 check-family check-bricks check-odd-family check-catalogue check-rings

check: check-certificates check-kuca check-v45 check-family check-bricks check-odd-family check-catalogue check-rings
	@echo "all checks passed"

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/vscan: src/vscan.c | $(BUILD)
	$(CC) -O3 -o $@ $< -lm

$(BUILD)/%: checks/%.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< -lm

check-certificates:
	@echo "== every committed certificate, by the independent verifier"
	$(PY) src/verify.py --strict $(CERTS)/*.json

check-kuca: $(BUILD)/kuca_pairs
	@echo "== the seven odd-seed counterexamples to Kuca's Conjecture 1.1, regenerated from their seeds"
	$(BUILD)/kuca_pairs
	@echo "== V(7,9) again, by a second implementation (Python)"
	$(PY) checks/kuca_pairs.py 7 9 170520 2218

check-v45:
	@echo "== V(4,5): the generating graph of the counterexample to Conjecture 2.1"
	$(PY) checks/graph.py $(CERTS)/4-5.json --expect v45

check-family:
	@echo "== V(1,m,m+2) for every m >= 7, and a brute-force cross-check for m <= 40"
	$(PY) checks/family.py --brute 40

check-bricks: $(BUILD)/catalogue
	@echo "== bricks in V(2,n): addresses, ranks, forbidden shapes, count law, the catalogue shape by shape"
	$(BUILD)/catalogue 15 --dump > $(BUILD)/shapes15.txt
	$(PY) checks/bricks.py --shapes $(BUILD)/shapes15.txt $(CERTS)/2-7.json $(CERTS)/2-11.json $(CERTS)/2-13.json $(CERTS)/2-15.json $(CERTS)/2-21.json
	$(PY) checks/bricks.py $(CERTS)/2-19.json $(CERTS)/2-73.json --sample 1000

check-odd-family:
	@echo "== V(8, 10+16k, 19+24k): the conjectured formulas at k = 0..3"
	@for k in 0 1 2 3; do a=$$((10+16*k)); c=$$((19+24*k)); \
	  $(PY) checks/graph.py $(CERTS)/8-$$a-$$c.json --expect odd-family:$$k || exit 1; done

check-catalogue: $(BUILD)/catalogue
	@echo "== the brick catalogue through width 20"
	$(BUILD)/catalogue 20

check-rings:
	@echo "== reconstruction from three masks of empty pairs"
	$(PY) checks/rings.py 16

long: $(BUILD)/catalogue $(BUILD)/threedot $(BUILD)/kuca_pairs
	$(BUILD)/kuca_pairs 15 23 136642014 23466656 20000 graph
	$(PY) checks/kuca_pairs.py
	$(BUILD)/catalogue 26
	$(BUILD)/threedot 1600000 2048 1
	$(PY) checks/family.py --brute 130
	$(PY) checks/bricks.py $(CERTS)/2-19.json $(CERTS)/2-73.json
	$(PY) checks/rings.py 20

certificates: $(BUILD)/vscan
	$(BUILD)/vscan 4 5 4096 --cert $(CERTS)/4-5.json
	$(BUILD)/vscan 2 5 1048576 --cert $(CERTS)/2-5.json
	$(BUILD)/vscan 2 7 4096 --cert $(CERTS)/2-7.json
	$(BUILD)/vscan 2 11 32768 --cert $(CERTS)/2-11.json
	$(BUILD)/vscan 2 13 65536 --cert $(CERTS)/2-13.json
	$(BUILD)/vscan 2 15 262144 --cert $(CERTS)/2-15.json
	$(BUILD)/vscan 2 19 4194304 --cert $(CERTS)/2-19.json
	$(BUILD)/vscan 2 21 65536 --cert $(CERTS)/2-21.json
	$(BUILD)/vscan 2 73 4194304 --cert $(CERTS)/2-73.json
	$(BUILD)/vscan 6 17 1048576 --cert $(CERTS)/6-17.json
	$(BUILD)/vscan 6 19 1048576 --cert $(CERTS)/6-19.json
	$(BUILD)/vscan 1,14,19 4194304 --cert $(CERTS)/1-14-19.json
	$(BUILD)/vscan 8,13,14 4194304 --cert $(CERTS)/8-13-14.json
	$(BUILD)/vscan 2,7,10 4194304 --cert $(CERTS)/2-7-10.json
	@for k in 0 1 2 3; do a=$$((10+16*k)); c=$$((19+24*k)); \
	  $(BUILD)/vscan 8,$$a,$$c 262144 --cert $(CERTS)/8-$$a-$$c.json; done

clean:
	rm -rf $(BUILD)

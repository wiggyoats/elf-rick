P=../../..
OBJ=$(patsubst gen/%.cpp,$(P)/build/comorph/%.o,$(wildcard gen/*.cpp))
$(P)/build/comorph/%.o: gen/%.cpp
	@mkdir -p $(P)/build/comorph
	@g++ -std=c++20 -O1 -ffp-contract=off -fsyntax-only -I$(P)/src -c $< 2> $(P)/build/comorph/$*.err && touch $@ || (echo FAIL $*; true)
all: $(OBJ)

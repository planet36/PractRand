#include "PractRand_full.h"
#include "PractRand/RNGs/all.h"

#include "PractRand/RNGs/other/cbuf.h"
#include "PractRand/RNGs/other/indirection.h"
#include "PractRand/RNGs/other/lcgish.h"
#include "PractRand/RNGs/other/mt19937.h"
#include "PractRand/RNGs/other/oddball.h"
#include "PractRand/RNGs/other/simple.h"
#include "PractRand/RNGs/other/special.h"
#include "PractRand/RNGs/other/transform.h"

#include "RNG_from_name.h"

#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <print>
#include <string>

extern "C" {
#include <TestU01.h>
}


//PractRand RNG to TestU01 adaptor
static uint8_t reverse_bits8[256];
class PractRand_unif01_buffered_adaptor {
	//the buffering is done for 64 bit RNGs
	//since it doesn't hurt non-64-bit RNGs much I only bothered with the buffering implementation
	PractRand::RNGs::vRNG* real_rng;
	int used = N;
	static void init_reverse_bits() {
		for (int i = 0; i < 256; i++) {
			uint8_t reversed = 0;
			auto tmp = static_cast<uint8_t>(i);
			for (int b = 0; b < 8; b++) {
				if (tmp & (1 << b)) reversed |= 1 << (b ^ 7);
			}
			reverse_bits8[i] = reversed;
		}
	}
	static uint32_t bit_reverse32(uint32_t in) {
		return (uint32_t(reverse_bits8[(in >> 0) & 255]) << 24) | (uint32_t(reverse_bits8[(in >> 8) & 255]) << 16) | (uint32_t(reverse_bits8[(in >> 16) & 255]) << 8) | (uint32_t(reverse_bits8[(in >> 24) & 255]) << 0);
	}
	static uint32_t byte_reverse32(uint32_t in) {
		return ((in & 255) << 24) | ((in & 0xff00) << 8) | ((in & 0xff0000) >> 8) | ((in & 0xff000000) >> 24);
	}

	static constexpr int BLOCKS = 1;
	static constexpr int N = BLOCKS * PractRand::Tests::TestBlock::SIZE / 4;
	PractRand::Tests::TestBlock blocks[BLOCKS]{};

	void refill() {
		used = 0;
		blocks[0].fill(real_rng, BLOCKS);
	}
	unsigned long buffered_get32() {
		if (used < N) return blocks[0].as32[used++];
		refill();
		return blocks[0].as32[used++];
	}
	static unsigned long _unif01_buffered_GetBits(void* /*param*/, void* rng_) {
		auto* rng = static_cast<PractRand_unif01_buffered_adaptor*>(rng_);
		return rng->buffered_get32();
	}
	static unsigned long _unif01_buffered_bitreversed_GetBits(void* /*param*/, void* rng_) {
		auto* rng = static_cast<PractRand_unif01_buffered_adaptor*>(rng_);
		return bit_reverse32(rng->buffered_get32());
	}
	static unsigned long _unif01_buffered_bytereversed_GetBits(void* /*param*/, void* rng_) {
		auto* rng = static_cast<PractRand_unif01_buffered_adaptor*>(rng_);
		return byte_reverse32(rng->buffered_get32());
	}
	static double _unif01_buffered_GetU01(void* param, void* rng_) { return _unif01_buffered_GetBits(param, rng_) / 4294967296.0; }
	static double _unif01_buffered_bitreversed_GetU01(void* param, void* rng_) { return _unif01_buffered_bitreversed_GetBits(param, rng_) / 4294967296.0; }
	static double _unif01_buffered_bytereversed_GetU01(void* param, void* rng_) { return _unif01_buffered_bytereversed_GetBits(param, rng_) / 4294967296.0; }
	static void _unif01_Write(void* /*rng*/) { std::println("(printing RNG states is not supported)"); }
public:
	void bind( unif01_Gen* u, unif01_Gen* bit_reversed = nullptr, unif01_Gen* byte_reversed = nullptr) {
		u->GetBits = _unif01_buffered_GetBits;
		u->GetU01 = _unif01_buffered_GetU01;
		u->Write = _unif01_Write;
		u->name = strdup(real_rng->get_name().c_str());
		u->state = this;
		u->param = nullptr;
		if (bit_reversed) {
			init_reverse_bits();
			bit_reversed->GetBits = _unif01_buffered_bitreversed_GetBits;
			bit_reversed->GetU01 = _unif01_buffered_bitreversed_GetU01;
			bit_reversed->Write = _unif01_Write;
			bit_reversed->name = strdup((real_rng->get_name() + " [BIT REVERSED]").c_str());
			bit_reversed->state = this;
			bit_reversed->param = nullptr;
		}
		if (byte_reversed) {
			byte_reversed->GetBits = _unif01_buffered_bytereversed_GetBits;
			byte_reversed->GetU01 = _unif01_buffered_bytereversed_GetU01;
			byte_reversed->Write = _unif01_Write;
			byte_reversed->name = strdup((real_rng->get_name() + " [BYTE REVERSED]").c_str());
			byte_reversed->state = this;
			byte_reversed->param = nullptr;
		}
	}
	explicit PractRand_unif01_buffered_adaptor(PractRand::RNGs::vRNG* rng) : real_rng(rng) {}
};
//quality is 0 for SmallCrush, 1 for Crush, 2 for BigCrush, or 10 to 109 for Rabbit on 2^quality bits
void do_crush(PractRand::RNGs::vRNG* rng, int quality, int n = 1, int reversal_mode = 0) {
	swrite_Basic = FALSE;
	swrite_Parameters = FALSE;
	swrite_Collectors = FALSE;
	swrite_Counters = FALSE;
	swrite_Classes = FALSE;

	unif01_Gen gen{};
	unif01_Gen bit_reverse{};
	unif01_Gen byte_reverse{};
	PractRand_unif01_buffered_adaptor binding( rng );
	binding.bind(&gen, &bit_reverse, &byte_reverse);
	unif01_Gen* chosen = &gen;
	if (reversal_mode == 1) {
		chosen = &bit_reverse;
	}
	else if (reversal_mode == 2) {
		chosen = &byte_reverse;
	}
	int repeats[512];
	for (int& repeat : repeats) repeat = n;
	if (quality == 0) { bbattery_RepeatSmallCrush(chosen, repeats); }
	else if (quality == 1) { bbattery_RepeatCrush(chosen, repeats); }
	else if (quality == 2) { bbattery_RepeatBigCrush(chosen, repeats); }
	else { bbattery_RepeatRabbit(chosen, std::ldexp(1.0, quality), repeats); }
	std::free(gen.name);
	std::free(bit_reverse.name);
	std::free(byte_reverse.name);
}

bool interpret_seed(const std::string& seedstr, uint64_t& seed) {
	//would prefer strtol, but that is insufficiently portable when it has to handle 64 bit values
	uint64_t value = 0;
	int position = 0;
	if (seedstr.length() >= 3 && seedstr[0] == '0' && seedstr[1] == 'x') position = 2;
	while (position < std::ssize(seedstr)) {
		int c = seedstr[position++];
		if (value >> 60) return false;//too long
		value *= 16;
		if (c >= '0' && c <= '9') value += (c-'0');
		else if (c >= 'a' && c <= 'f') value += (c-'a')+10;
		else if (c >= 'A' && c <= 'F') value += (c-'A')+10;
		else return false;//invalid character
	}
	seed = value;
	return true;
}

int main(int argc, char** argv) { // NOLINT(bugprone-exception-escape)
/*
arguments:
	arg0 is the executable name
	arg1 is the RNG to use
	arg2 is 0 for SmallCrush, 1 for Crush, 2 for BigCrush, 10+ for Rabbit
	//arg3 is a bitfield - bits 0 & 1 dictate reversal,
		00: normal, 01: bit-reversed, 10: byte-reversed, 11: unused
		bit 2 dictates repeated testing (0: 1 time, 1: 4 times)
	arg3 is the 64 bit seed in hexadecimal - if omitted, a random 32 bit value will be chosen instead
*/
	if (argc < 3) {
		std::println("usage: {} rng_name crush_level [seed] [modifiers]", program_invocation_short_name);
		std::println("   rng_name: any recognized PractRand RNG name, e.g. jsf32");
		std::println("   crush_level: 0 or SmallCrush, 1 or Crush, 2 or BigCrush, or RabbitNN to");
		std::println("      run Rabbit on 2^(NN+10) bits, where NN is two digits from 00 to 99");
		std::println("   seed: either a 64 bit value in hexadecimal, or the word \"unspecified\"");
		std::println("      which will cause a 32 bit value to be randomly chosen");
		std::println("   modifiers: not yet implemented");
		std::exit(0);
	}
	PractRand::initialize_PractRand();
	RNG_Factories::register_recommended_RNGs();
	RNG_Factories::register_nonrecommended_RNGs();
	RNG_Factories::register_input_RNGs();
	std::string errmsg;
	PractRand::RNGs::vRNG* rng = RNG_Factories::create_rng(argv[1], &errmsg);
	if (!rng) {
		if (errmsg.empty()) std::println(stderr, "unrecognized RNG name \"{}\".  aborting.", argv[1]);
		else std::println(stderr, "{}", errmsg);
		std::exit(1);
	};
	int crush_level = -1;
	if (!std::strcmp(argv[2], "0") || !std::strcmp(argv[2], "SmallCrush")) { crush_level = 0; }
	else if (!std::strcmp(argv[2], "1") || !std::strcmp(argv[2], "Crush")) { crush_level = 1; }
	else if (!std::strcmp(argv[2], "2") || !std::strcmp(argv[2], "BigCrush")) { crush_level = 2; }
	else if (std::strlen(argv[2]) == 8 && !std::strncmp(argv[2], "Rabbit", 6) && argv[2][6] >= '0' && argv[2][6] <= '9' && argv[2][7] >= '0' && argv[2][7] <= '9') { crush_level = 10 + (argv[2][6] - '0') * 10 + (argv[2][7] - '0'); }
	else {
		std::println("failed to parse crush_level");
		std::println("aborting");
		std::exit(1);
	}

	uint64_t seed = 0;
	bool unspecified_seed = true;
	if (argc >= 4 && std::strcmp(argv[3], "unspecified") != 0) {
		unspecified_seed = !interpret_seed(argv[3], seed);
		if (unspecified_seed) {
			std::println("failed to parse seed value");
			std::println("aborting");
			std::exit(1);
		}
	}
	if (unspecified_seed) {
		PractRand::RNGs::Polymorphic::arbee good_rng(PractRand::SEED_AUTO);
		seed = good_rng.raw32();
	}
	int repetitions = 1;
	int backwards = 0;
	rng->seed(seed);
	std::println("starting do_crush\nrng = [{}], crush_level = {}, repetitions = {}, backwards = {}, seed = 0x{:X}", rng->get_name(), crush_level, repetitions, backwards, seed);
	do_crush(rng, crush_level, repetitions, backwards);
	delete rng;
	return 0;
}

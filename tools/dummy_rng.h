#pragma once

/*
A minimal RNG implementation, just enough to make it usable.
	PractRand requires three methods from PRNGs:
		one that returns raw 8, 16, 32, or 64 bit output
		one that returns the name of the PRNG
		and one that allows PractRand to interface with the PRNGs internal state
			if that's not possible for some reason, you can put in an empty implementation that does nothing
			but then default seeding methods won't work, and neither will state serialization/deserialization and anything that relies upon them
			as long as you're ready for those to fail, you can just give walk_state() an empty implementation
			but it's usually easier to give it a real implementation than to have to provide proper seeding functions, let alone the rest
Deliberately flawed, though still better than many platform's default RNGs

Actually, I change this all the time to whatever I'm looking at the moment - I see some PRNG code online, I paste it here to work with it briefly.

*/

#include "PractRand/rng_helpers.h"

#include <bit>

#if defined __GNUC__
#include <x86intrin.h>
#endif

class dummy_rng : public PractRand::RNGs::vRNG32 {
public:
	//declare state
	//uint64_t mix, old_mix, old_rot, old_output, weyl;
	uint32_t a, b, c, d;

	//and any helper methods you want, most of these aren't actually used by any particular algorithm:
	//static uint8_t rotate8(uint8_t v, int bits) { return (v << bits) | (v >> (8 - bits)); }
	//static uint16_t rotate16(uint16_t v, int bits) { return (v << bits) | (v >> (16 - bits)); }
	//static uint32_t rotate32(uint32_t v, int bits) { return (v << bits) | (v >> (32 - bits)); }
	//static uint64_t rotate64(uint64_t v, int bits) { return (v << bits) | (v >> (64 - bits)); }
	static uint32_t rotate_right16(uint32_t v, int bits) { return (v >> bits) | (v << (16 - bits)); }
	static uint32_t rotate_right32(uint32_t v, int bits) { return (v >> bits) | (v << (32 - bits)); }
	static uint64_t rotate_right64(uint64_t v, int bits) { return (v >> bits) | (v << (64 - bits)); }
	static void ADC(uint8_t& destination, uint8_t source, uint8_t& carry) { uint16_t x = destination; x += source + carry; destination = x; carry = (x >> (8 * sizeof(destination))) & 1; }
	static void ADC(uint16_t& destination, uint16_t source, uint16_t& carry) { uint32_t x = destination; x += source + carry; destination = x; carry = (x >> (8 * sizeof(destination))) & 1; }
	static void ADC(uint32_t& destination, uint32_t source, uint32_t& carry) { uint64_t x = destination; x += source + carry; destination = x; carry = (x >> (8 * sizeof(destination))) & 1; }
	static uint64_t byteswap64(uint64_t v) { return (uint64_t(uint8_t(v >> 0)) << 56) | (uint64_t(uint8_t(v >> 8)) << 48) | (uint64_t(uint8_t(v >> 16)) << 40) | (uint64_t(uint8_t(v >> 24)) << 32) | (uint64_t(uint8_t(v >> 32)) << 24) | (uint64_t(uint8_t(v >> 40)) << 16) | (uint64_t(uint8_t(v >> 48)) << 8) | (uint64_t(uint8_t(v >> 56)) << 0); }
	static uint32_t byteswap32(uint32_t v) { return (uint32_t(uint8_t(v >> 0)) << 24) | (uint32_t(uint8_t(v >> 8)) << 16) | (uint32_t(uint8_t(v >> 16)) << 8) | (uint32_t(uint8_t(v >> 24)) << 0); }
	static uint16_t byteswap16(uint16_t v) { return std::rotl(v, 8); }
	static uint16_t pseudo_bswap16(uint16_t v) { return (uint16_t((v >> 0) & 15) << 12) | (uint16_t((v >> 4) & 15) << 8) | (uint16_t((v >> 8) & 15) << 4) | (uint16_t((v >> 12) & 15) << 0); }
	static uint8_t pseudo_bswap8(uint8_t v) { return (((v >> 0) & 3) << 6) | (((v >> 2) & 3) << 4) | (((v >> 4) & 3) << 2) | (((v >> 6) & 3) << 0); }
	static uint8_t add_carry_u16(uint8_t carry_in, uint16_t input_value_A, uint16_t input_value_B, uint16_t* output_address) {
		// gcc doesn't seem to have _addcarry_u16, I don't actually care about performance here atm and it's easier to write a C wrapper than figure out something else
		uint32_t sum = input_value_A;
		sum += input_value_B;
		sum += carry_in;
		*output_address = uint16_t(sum);
		return sum >> 16;
	}

	//constructor, if necessary
	dummy_rng() {}
	dummy_rng(PractRand::SEED_AUTO_TYPE) { autoseed(); }
	dummy_rng(PractRand::SEED_NONE_TYPE) {}

	//implement algorithm
	uint32_t raw32() override {
		/*uint64_t next_mix = old_rot + old_output;
		old_output = 0x9e3779b97f4a7c15ull * mix;
		old_rot = std::rotl(old_mix, 18);
		old_mix = mix ^ weyl;
		mix = next_mix;
		weyl += 0x9e3779b97f4a7c15ull;
		return old_output;//*/

		/*a += b;
		b ^= c;
		c += d;
		d ^= e * 9;
		e += a;
		a = std::rotl(a, 12);
		c = std::rotl(c, 19);
		return b;//*/
		/*a += b;
		b ^= c;
		c += d;
		d ^= a;
		c = std::rotl(c, 19);
		return a;//*/

		/*uint64_t tmp = a + c;
		c = c * 9 + 149;
		//c *= 0x9e3779b9;
		a += b;
		b ^= tmp;
		return tmp;//*/

		/*uint64_t old = a + b;
		a = b * 0x9e3779b97f4a7c15ull;//0x7f4a7c15;
		b = std::rotl(c, 27); // ~failed at 38 on sh32, 41+ on sh27
		c = old;
		return a;//*/

		/*uint32_t old = a + c;
		a = b * 0x7f4a7c15; //	0	1	2	3	4	5	6	7	8	9	10	11	12	13	14	15	16	17	18	19	20	21	22	23	24	25	26	27	28	29	30	31
		b = std::rotl(b, 31);//	11	16	18	24	26	28	31	37	37	37	37	36	37	36	37	36	34	37	36	36	36	38*	37	36	36	25	24	24	21	21	16	16
		c++;
		b ^= old;
		return a;//*/

		/*uint32_t old = a + b;
		a = b * 0x7f4a7c15;		//	0	1	2	3	4	5	6	7	8	9	10	11	12	13	14	15	16	17	18	19	20	21	22	23	24	25	26	27	28	29	30	31
		b = std::rotl(old, 15);	//	10	16	16	21	21	21	21	28	35	35	36	37	37	37	37	>34
		return a;//*/

		/*uint32_t old = a + b + c++;
		a = b * 0x7f4a7c15;   //	0	1	2	3	4	5	6	7	8	9	10	11	12	13	14	15	16	17	18	19	20	21	22	23	24	25	26	27	28	29	30	31
		b = std::rotl(old, 8); //	13	16	16	21	21	21	21	29	>42		>42
		return a;//*/

		/*uint32_t old = a + b;
		a = b * 0x7f4a7c15;   //	0	1	2	3	4	5	6	7	8	9	10	11	12	13	14	15	16	17	18	19	20	21	22	23	24	25	26	27	28	29	30	31
		b = std::rotl(old, 11); //	11	16	16	21	21	21	21	28	34	35	37	36	36	37	37	36	35	36	37	36	36	37	35	34	33	25	22	20	20	20	19	18
		return a;//*/

		/*uint32_t old = a + b;
		a = b * 0x7f4a7c15 ^ c++;  //	0	1	2	3	4	5	6	7	8	9	10	11	12	13	14	15	16	17	18	19	20	21	22	23	24	25	26	27	28	29	30	31
		b = std::rotl(old, 8);      //	12	16	16	24	26	29	31	37	>45
		return a;//*/

		uint64_t tmp = a * uint64_t(0x9e3779b97f4a7c15ull);
		uint32_t tmp_low = uint32_t(tmp), tmp_high = uint32_t(tmp >> 32);
		a = b ^ tmp_high;
		b = tmp_low;
		return b;

		//a = byteswap64(a * 0x9e3779b97f4a7c15ull);
		//return a;

		/*uint64_t high_result;
		uint64_t old1 = a << 1;
		uint64_t old2 = b;
		a = _umul128(0x9e3779b97f4a7c15ull, a, &high_result);
		b = b * 0x9e3779b97f4a7c15ull + high_result + old1;
		unsigned char carry;
		carry = _addcarry_u64(0, a, 1, &a);
		_addcarry_u64(carry, b, 0, &b);
		return old2;//*/

		/* // this does pretty well on tests for a 48 bit PRNG, failing DC9 at 2^40 bytes, passing everything else
		a = std::rotl(a, 5) ^ (b & c);
		b = std::rotl(b, 7) ^ c;
		c = std::rotl(c, 10) ^ (a + b);
		return b;//*/
	}
	//allow PractRand to be aware of your internal state
	//uses include: default seeding mechanism (individual PRNGs can override), state serialization/deserialization, maybe eventually some avalanche testing tools
	void walk_state(PractRand::StateWalkingObject* walker) override {
		//walker->handle(mix); walker->handle(old_rot); walker->handle(old_output); walker->handle(old_mix); walker->handle(weyl);
		walker->handle(a); walker->handle(b); walker->handle(c);
		walker->handle(d);
	}
	//seeding from integers
	//not strictly necessary, in the absence of such a method a default seeding-from-integer path will use walk_state to set the member variables to a hash of the seed
	//note that a separate path exists for seeding-from-output-of-another-PRNG
	/*void seed(uint64_t sv) {
		mix = old_rot = old_output = old_mix = 0;
		weyl = sv;
		for (int i = 0; i < 10; i++) raw16();
	}*/

	//any name you want
	[[nodiscard]] std::string get_name() const override { return "dummy_rng"; }
};

/*
The above class is enough to create a PRNG compatible with PractRand.
You can pass that to any non-template function in PractRand expecting a polymorphic RNG and it should work fine.
(some template functions in PractRand require additional metadata or other weirdness)
HOWEVER, that is not enough to allow this (or any other) command line tool to recognize the name of your RNG from the command line.
For that, search for the line mentioning RNG_factory_index["dummy_rng"] in the "main" function,
that line allows it to recognize "dummy" on the command line as corresponding to this class.
*/

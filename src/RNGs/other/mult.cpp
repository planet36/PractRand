#include "PractRand/RNGs/other/mult.h"
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"
#include "PractRand/rng_internals.h"
//#include "PractRand/test_helpers.h"
#include <bit>
#include <cstdint>
#include <sstream>
#include <string>

namespace PractRand::RNGs::Polymorphic::NotRecommended {
				uint32_t lcg32of64_varqual::raw32() {
					state = state * 1103515245 + 12345;
					return uint32_t(state >> outshift);
				}
				std::string lcg32of64_varqual::get_name() const {
					std::ostringstream str;
					str << "lcg(32," << (32 + outshift) << ")";
					return str.str();
				}
				void lcg32of64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint16_t lcg16of64_varqual::raw16() {
					state = state * 1103515245 + 12345;
					return uint16_t(state >> outshift);
				}
				std::string lcg16of64_varqual::get_name() const {
					std::ostringstream str;
					str << "lcg(16," << (16 + outshift) << ")";
					return str.str();
				}
				void lcg16of64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint8_t lcg8of64_varqual::raw8() {
					state = state * 1103515245 + 12345;
					return uint8_t(state >> outshift);
				}
				std::string lcg8of64_varqual::get_name() const {
					std::ostringstream str;
					str << "lcg(8," << (8 + outshift) << ")";
					return str.str();
				}
				void lcg8of64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}

				uint32_t lcg32of128_varqual::raw32() {
					//large multiplication is much harder to write in C (than asm)
					//made some compromises here... restricting the multiplier to 32 bits
					//which would hurt quality some, being so small compared to the state
					//but I think the correct comparison is to the output window, not the state
					//which is only 16 bits, so it should all be good
					const uint32_t multiplier = 1103515245;
					const uint64_t adder = 1234567;
					uint64_t a = uint32_t(low) * uint64_t(multiplier);
					uint64_t b = (low >> 32) * uint64_t(multiplier);
					uint64_t old = low;
					low = a + (b << 32);
					b += a >> 32;
					high *= multiplier;
					high += b >> 32;
					high += old;//adds 2**64 to the multiplier
					low += adder;
					if (a < adder) high++;
					if (outshift >= 64) return uint32_t(high >> (outshift-64));
					if (outshift > 32) return uint32_t( (low >> outshift) | (high << (64-outshift)) );
					return uint32_t(low >> outshift);
				}
				std::string lcg32of128_varqual::get_name() const {
					std::ostringstream str;
					str << "lcg(32," << (32 + outshift) << ")";
					return str.str();
				}
				void lcg32of128_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low);
					walker->handle(high);
				}
				uint16_t lcg16of128_varqual::raw16() {
					const uint32_t multiplier = 1103515245;
					const uint64_t adder = 1234567;
					uint64_t a = uint32_t(low) * uint64_t(multiplier);
					uint64_t b = (low >> 32) * uint64_t(multiplier);
					uint64_t old = low;
					low = a + (b << 32);
					b += a >> 32;
					high *= multiplier;
					high += b >> 32;
					high += old;//adds 2**64 to the multiplier
					low += adder;
					if (a < adder) high++;
					if (outshift >= 64) return uint16_t(high >> (outshift-64));
					if (outshift > 48) return uint16_t( (low >> outshift) | (high << (64-outshift)) );
					return uint16_t(low >> outshift);
				}
				std::string lcg16of128_varqual::get_name() const {
					std::ostringstream str;
					str << "lcg(16," << (16 + outshift) << ")";
					return str.str();
				}
				void lcg16of128_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low);
					walker->handle(high);
				}
				uint8_t lcg8of128_varqual::raw8() {
					const uint32_t multiplier = 1103515245;
					const uint64_t adder = 1234567;
					uint64_t a = uint32_t(low) * uint64_t(multiplier);
					uint64_t b = (low >> 32) * uint64_t(multiplier);
					uint64_t old = low;
					low = a + (b << 32);
					b += a >> 32;
					high *= multiplier;
					high += b >> 32;
					high += old;//adds 2**64 to the multiplier
					low += adder;
					if (a < adder) high++;
					if (outshift >= 64) return uint8_t(high >> (outshift-64));
					if (outshift > 56) return uint8_t( (low >> outshift) | (high << (64-outshift)) );
					return uint8_t(low >> outshift);
				}
				std::string lcg8of128_varqual::get_name() const {
					std::ostringstream str;
					str << "lcg(8," << (8 + outshift) << ")";
					return str.str();
				}
				void lcg8of128_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low);
					walker->handle(high);
				}


				//similar to lcg16of32, but with a longer period
				uint16_t lcg16of32_extended::raw16() {
					state = state * 1103515245 + add;
					if (!(state & 0x7fff)) add += 2;
					return uint16_t(state >> 16);
				}
				std::string lcg16of32_extended::get_name() const {return "lcg16of32_extended";}
				void lcg16of32_extended::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
					walker->handle(add);
					add |= 1;
				}

				//similar to lcg32, but with a longer period
				uint32_t lcg32_extended::raw32() {
					state = state * 1103515245 + add;
					if (!(state & 0x7fff)) add += 2;
					return state;
				}
				std::string lcg32_extended::get_name() const {return "lcg32_extended";}
				void lcg32_extended::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
					walker->handle(add);
					add |= 1;
				}

				uint32_t clcg32of96_varqual::raw32() {
					lcg1 = lcg1 * 1103515245 + 12345;
					uint64_t tmp = uint64_t(lcg2) * 1579544716;
					lcg2 = uint32_t(tmp & 0x7FffFFff) + uint32_t(tmp >> 33) + 1;
					return lcg2 + uint32_t(lcg1 >> outshift);
				}
				std::string clcg32of96_varqual::get_name() const {
					std::ostringstream str;
					str << "clcg(32," << (32 + outshift + 32) << ")";
					return str.str();
				}
				void clcg32of96_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(lcg1); walker->handle(lcg2);
					if (!lcg2) lcg2 = 1;
				}
				uint16_t clcg16of96_varqual::raw16() {
					lcg1 = lcg1 * 1103515245 + 12345;
					uint64_t tmp = uint64_t(lcg2) * 1579544716;
					lcg2 = uint32_t(tmp & 0x7FffFFff) + uint32_t(tmp >> 33) + 1;
					return uint16_t(lcg2 >> 12) + uint16_t(lcg1 >> outshift);
					//return uint16_t((lcg2 + lcg1) >> outshift);
				}
				std::string clcg16of96_varqual::get_name() const {
					std::ostringstream str;
					str << "clcg(16," << (16 + outshift + 32) << ")";
					return str.str();
				}
				void clcg16of96_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(lcg1); walker->handle(lcg2);
					if (!lcg2) lcg2 = 1;
				}
				uint8_t clcg8of96_varqual::raw8() {
					lcg1 = lcg1 * 1103515245 + 12345;
					uint64_t tmp = lcg2 * uint64_t(1579544716);
					lcg2 = uint32_t(tmp & 0x7FffFFff) + uint32_t(tmp >> 33) + 1;
					return uint8_t(lcg2) + uint8_t(lcg1 >> outshift);
				}
				std::string clcg8of96_varqual::get_name() const {
					std::ostringstream str;
					str << "clcg(8," << (8 + outshift + 32) << ")";
					return str.str();
				}
				void clcg8of96_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(lcg1); walker->handle(lcg2);
					if (!lcg2) lcg2 = 1;
				}

				void pcg32::seed(uint64_t s) { state = 0; raw32(); state += s; raw32(); }
				uint32_t pcg32::raw32() {
					uint64_t oldstate = state;
					state = state * 0x5851f42d4c957f2dULL + inc;
					auto xorshifted = uint32_t(((oldstate >> 18U) ^ oldstate) >> 27U);
					auto rot = uint32_t(oldstate >> 59U);
					return (xorshifted >> rot) | (xorshifted << ((~rot + 1U) & 31));
				}
				std::string pcg32::get_name() const {
					if (inc == 0xda3e39cb94b95bdbULL) return "pcg32";
					std::ostringstream str;
					str << "pcg32(" << std::hex << inc << ")";
					return str.str();
				}
				void pcg32::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				void pcg32_norot::seed(uint64_t s) { state = 0; raw32(); state += s; raw32(); }
				uint32_t pcg32_norot::raw32() {
					uint64_t oldstate = state;
					state = state * 0x5851f42d4c957f2dULL + inc;
					auto xorshifted = uint32_t(((oldstate >> 18U) ^ oldstate) >> 27U);
					return xorshifted;
					//auto rot = uint32_t(oldstate >> 59u);
					//return (xorshifted >> rot) | (xorshifted << ((~rot + 1u) & 31));
				}
				std::string pcg32_norot::get_name() const {
					if (inc == 0xda3e39cb94b95bdbULL) return "pcg32_norot";
					std::ostringstream str;
					str << "pcg32_norot(" << std::hex << inc << ")";
					return str.str();
				}
				void pcg32_norot::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				void cmrg32of192::seed(uint64_t s) {
					n1m0 = uint32_t(s);
					n1m1 = n1m2 = 1;
					n2m0 = uint32_t(s >> 32);
					n2m1 = n2m2 = 1;
				}
				uint32_t cmrg32of192::raw32() {
					uint64_t n1 = (uint64_t(n1m1) * 1403580 - uint64_t(n1m2) * 810728) % ((1ULL << 32) - 209);
					uint64_t n2 = (uint64_t(n2m0) * 527612 - uint64_t(n2m2) * 1370589) % ((1ULL << 32) - 22853);
					n1m2 = n1m1;
					n1m1 = n1m0;
					n1m0 = uint32_t(n1);
					n2m2 = n2m1;
					n2m1 = n2m0;
					n2m0 = uint32_t(n2);
					return uint32_t(n1 + n2);
				}
				std::string cmrg32of192::get_name() const {return "cmrg32of192";}
				void cmrg32of192::walk_state(StateWalkingObject* walker) {
					walker->handle(n1m0);
					walker->handle(n1m1);
					walker->handle(n1m2);
					walker->handle(n2m0);
					walker->handle(n2m1);
					walker->handle(n2m2);
				}

				uint32_t xsh_lcg_bad::raw32() {
					uint64_t tmp = x1 ^ (x1 << 11);
					x1 = x2;
					x2 = x3;
					x3 = x0;
					x0 = (x0 >> 19) ^ tmp ^ (tmp >> 8);
					lcg = (lcg * 279470273) % 4294967291;
					return uint32_t(x0 ^ lcg);
				}
				std::string xsh_lcg_bad::get_name() const { return "xsh_lcg_bad"; }
				void xsh_lcg_bad::seed(uint64_t s) {
					x1 = s;
					x0 = x2 = x3 = 0xFFffFFffFFffFFffULL;//changed to prevent the bad all-zeroes case
					lcg = 2233445566;
					for (int i = 0; i < 64; i++) raw32();
				}
				void xsh_lcg_bad::walk_state(StateWalkingObject* walker) {
					walker->handle(x0);
					walker->handle(x1);
					walker->handle(x2);
					walker->handle(x3);
					walker->handle(lcg);
				}


				uint16_t mmr16::raw16() {
					uint16_t old = a;
					a = b * 0x69ad;
					b = std::rotl(b, 7) ^ c;
					c = std::rotl(c, 5) + old;
					return old;
				}
				std::string mmr16::get_name() const { return "mmr16"; }
				void mmr16::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(c);
				}
				uint32_t mmr32::raw32() {
					uint32_t old = a;
					a = b * 0xAC4969AD;
					b = std::rotl(b, 13) ^ c;
					c = std::rotl(c, 9) + old;
					return old;
				}
				std::string mmr32::get_name() const { return "mmr32"; }
				void mmr32::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(c);
				}

				uint16_t garthy16::raw16() {
					if (!counter) scale += 2;
					scale += 2;
					uint16_t temp = value * scale;
					value += std::rotl(temp, 7) ^ counter++;
					return value;
				}
				std::string garthy16::get_name() const { return "garthy16"; }
				void garthy16::walk_state(StateWalkingObject* walker) {
					walker->handle(value); walker->handle(counter); walker->handle(scale);
					scale |= 1;
				}
				uint32_t garthy32::raw32() {
					if (!counter) scale += 2;
					scale += 2;
					uint32_t temp = value * scale;
					value += std::rotl(temp, 13) ^ counter++;
					return value;
				}
				std::string garthy32::get_name() const {return "garthy32";}
				void garthy32::walk_state(StateWalkingObject* walker) {
					walker->handle(value); walker->handle(counter); walker->handle(scale);
					scale |= 1;
				}

				uint16_t binarymult16::raw16() {
					//with Bays-Durham shuffle (size 16) fails @ 32 GB
					uint16_t old = a;
					a = b * (c | 1);
					b = c ^ (old >> 7);
					c ^= old + d++;
					return a;
				}
				std::string binarymult16::get_name() const {return "binarymult16";}
				void binarymult16::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c); walker->handle(d);
				}
				uint32_t binarymult32::raw32() {
					uint32_t old = a;
					a = b * (c | 1);
					b = c ^ (old >> 13);
					c ^= old + d++;
					return a;
				}
				std::string binarymult32::get_name() const {return "binarymult32";}
				void binarymult32::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c); walker->handle(d);
				}

				uint16_t rxmult16::raw16() {
					if (!a) {c++; if (!c) {c=1; d+=2;}}
					a = a * 0x9ad + d;
					b = (std::rotl(b, 7) + a) ^ c;
					uint16_t tmp = b * 5245;
					tmp ^= tmp >> 8;
					return tmp + a;
				}
				std::string rxmult16::get_name() const {return "rxmult16";}
				void rxmult16::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c); walker->handle(d);
					d |= 1;
				}

				uint64_t multish2x64::raw64() {
					uint64_t old = ~a;
					a = (a * 0xa536c4b9) + b;
					b += std::rotl(old, 21);
					return old;
				}
				std::string multish2x64::get_name() const {return "multish2x64";}
				void multish2x64::walk_state(StateWalkingObject* walker ) {
					walker->handle(a); walker->handle(b);
				}
				uint32_t multish3x32::raw32() {
					uint32_t old = a;
					a = (b * 0xa536c4b9) + c++;
					b = std::rotl(b, 7) + old;
					return old;
				}
				std::string multish3x32::get_name() const {return "multish3x32";}
				void multish3x32::walk_state(StateWalkingObject* walker ) {
					walker->handle(a); walker->handle(b); walker->handle(c);
				}
				uint16_t multish4x16::raw16() {
					uint16_t old = a;
					if (!c++) d++;
					a = (b^d) * 0x96b9 + c;
					b = std::rotl(b, 5) ^ old;
					return old;
				}
				std::string multish4x16::get_name() const {return "multish4x16";}
				void multish4x16::walk_state(StateWalkingObject* walker ) {
					walker->handle(a); walker->handle(b); walker->handle(c); walker->handle(d);
				}

				uint16_t mwrca16::raw16() {
					uint16_t old = a * 0xa395;
					a ^= std::rotl(b, 8);
					b = old;
					return a+b;
				}
				std::string mwrca16::get_name() const { return "mwrca16"; }
				void mwrca16::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
				}
				uint32_t mwrca32::raw32() {
					uint32_t old = a * 0x5925a395;
					a ^= std::rotl(b, 16);
					b = old;
					return a+b;
				}
				std::string mwrca32::get_name() const { return "mwrca32"; }
				void mwrca32::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
				}

				uint16_t mwrcc16::raw16() {
					uint16_t old = a * 0xa395;
					a += counter++;
					a ^= std::rotl(b, 8);
					b = old;
					return a;
				}
				std::string mwrcc16::get_name() const { return "mwrcc16"; }
				void mwrcc16::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(counter);
				}
				uint32_t mwrcc32::raw32() {
					uint32_t old = a * 0x5925a395;
					a += counter++;
					a ^= std::rotl(b, 16);
					b = old;
					return a;
				}
				std::string mwrcc32::get_name() const { return "mwrcc32"; }
				void mwrcc32::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(counter);
				}

				uint16_t mwrcca16::raw16() {
					uint16_t old = a * 0xa395;
					a += counter++;
					a ^= std::rotl(b, 8);
					b = old;
					return a+b;
				}
				std::string mwrcca16::get_name() const { return "mwrcca16"; }
				void mwrcca16::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(counter);
				}
				uint32_t mwrcca32::raw32() {
					uint32_t old = a * 0x5925a395;
					a += counter++;
					a ^= std::rotl(b, 16);
					b = old;
					return a+b;
				}
				std::string mwrcca32::get_name() const { return "mwrcca32"; }
				void mwrcca32::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(counter);
				}

				uint16_t old_mwlac16::raw16() {
					uint16_t oa = 0;
					oa = a;
					a = (b * 0x9785) ^ (a >> 7);
					b = c + (oa >> 2);
					c = d;
					d += ~oa;
					return c;
				}
				std::string old_mwlac16::get_name() const { return "old_mwlac16"; }
				void old_mwlac16::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c); walker->handle(d);
				}
				uint16_t mwlac_varA::raw16() {
					uint16_t oa = 0;
					oa = a * 0x9785;//   1001011110000101
					a = b ^ std::rotl(a, 7);
					b += c;
					c = oa;
					return c;
				}
				std::string mwlac_varA::get_name() const { return "mwlac_varA"; }
				void mwlac_varA::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c);
				}
				uint16_t mwlac_varB::raw16() {
					uint16_t oa = 0;
					oa = a * 0x9785;//   1001011110000101
					b = std::rotl(b, 13);
					a = b ^ std::rotl(a, 7);
					b += c;
					c = oa;
					return c;
				}
				std::string mwlac_varB::get_name() const { return "mwlac_varB"; }
				void mwlac_varB::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c);
				}
				uint16_t mwlac_varC::raw16() {
					a *= 0x9785;//   1001011110000101
					b = std::rotl(b, 5);
					c = std::rotl(c, 13);
					b ^= a;
					a ^= c;
					c += b;
					return b;
				}
				std::string mwlac_varC::get_name() const { return "mwlac_varC"; }
				void mwlac_varC::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c);
				}
				uint16_t mwlac_varD::raw16() {
					a += b;
					b -= c;
					c += a;
					a *= 0x9785;//   1001011110000101
					b = std::rotl(b, 7);
					c = std::rotl(c, 4);
					return a;
				}
				std::string mwlac_varD::get_name() const { return "mwlac_varD"; }
				void mwlac_varD::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c);
				}
				uint16_t mwlac_varE::raw16() {
					c ^= a;
					a += b;
					b -= c;
					a += c;
					c *= 0x9785;//   1001011110000101
					//shift:	1	2	3	4	5	6	7	8	9	10	11	12	13	14	15
					//						37	39-	41	34-	34	38-	39	38-	35	20
					b = std::rotl(b, 6);
					return a;
				}
				std::string mwlac_varE::get_name() const { return "mwlac_varE"; }
				void mwlac_varE::walk_state(StateWalkingObject* walker) {
					walker->handle(a); walker->handle(b); walker->handle(c);
				}

				uint32_t mwc64x::raw32() {
					uint32_t c = state >> 32;
					auto x = uint32_t(state);
					state = x * uint64_t(4294883355U) + c;
					return x ^ c;
				}
				std::string mwc64x::get_name() const { return "mwc64x"; }
				void mwc64x::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}

				uint32_t xlcg32of64_varqual::raw32() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					state = (state ^ X) * M;
					return uint32_t(state >> outshift);
				}
				std::string xlcg32of64_varqual::get_name() const {
					std::ostringstream str;
					str << "xlcg(32," << (32 + outshift) << ")";
					return str.str();
				}
				void xlcg32of64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint16_t xlcg16of64_varqual::raw16() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					state = (state ^ X) * M;
					return uint16_t(state >> outshift);
				}
				std::string xlcg16of64_varqual::get_name() const {
					std::ostringstream str;
					str << "xlcg(16," << (16 + outshift) << ")";
					return str.str();
				}
				void xlcg16of64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint8_t xlcg8of64_varqual::raw8() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					state = (state ^ X) * M;
					return uint8_t(state >> outshift);
				}
				std::string xlcg8of64_varqual::get_name() const {
					std::ostringstream str;
					str << "xlcg(8," << (8 + outshift) << ")";
					return str.str();
				}
				void xlcg8of64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint32_t xlcg32of128_varqual::raw32() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					uint64_t a = uint32_t(low) * uint64_t(M);
					uint64_t b = (low >> 32) * uint64_t(M);
					low = a + (b << 32);
					b += a >> 32;
					high = high * M + (b >> 32);
					low ^= X;
					if (outshift >= 64) return uint16_t(high >> (outshift - 64));
					if (outshift > 48) return uint16_t((low >> outshift) | (high << (64 - outshift)));
					return uint16_t(low >> outshift);
				}
				std::string xlcg32of128_varqual::get_name() const {
					std::ostringstream str;
					str << "xlcg(32," << (32 + outshift) << ")";
					return str.str();
				}
				void xlcg32of128_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low); walker->handle(high);
				}
				uint16_t xlcg16of128_varqual::raw16() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					uint64_t a = uint32_t(low) * uint64_t(M);
					uint64_t b = (low >> 32) * uint64_t(M);
					low = a + (b << 32);
					b += a >> 32;
					high = high * M + (b >> 32);
					low ^= X;
					if (outshift >= 64) return uint16_t(high >> (outshift - 64));
					if (outshift > 48) return uint16_t((low >> outshift) | (high << (64 - outshift)));
					return uint16_t(low >> outshift);
				}
				std::string xlcg16of128_varqual::get_name() const {
					std::ostringstream str;
					str << "xlcg(16," << (16 + outshift) << ")";
					return str.str();
				}
				void xlcg16of128_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low); walker->handle(high);
				}
				uint8_t xlcg8of128_varqual::raw8() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					uint64_t a = uint32_t(low) * uint64_t(M);
					uint64_t b = (low >> 32) * uint64_t(M);
					low = a + (b << 32);
					b += a >> 32;
					high = high * M + (b >> 32);
					low ^= X;
					if (outshift >= 64) return uint8_t(high >> (outshift - 64));
					if (outshift > 56) return uint8_t((low >> outshift) | (high << (64 - outshift)));
					return uint8_t(low >> outshift);
				}
				std::string xlcg8of128_varqual::get_name() const {
					std::ostringstream str;
					str << "xlcg(8," << (8 + outshift) << ")";
					return str.str();
				}
				void xlcg8of128_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low); walker->handle(high);
				}

				uint32_t cxlcg32of96_varqual::raw32() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					lcg1 = (lcg1 ^ X) * M;
					uint64_t tmp = lcg2 * uint64_t(1579544716);
					lcg2 = uint32_t(tmp & 0x7FffFFff) + uint32_t(tmp >> 33) + 1;
					return lcg2 + uint32_t(lcg1 >> outshift);
				}
				std::string cxlcg32of96_varqual::get_name() const {
					std::ostringstream str;
					str << "cxlcg(32," << (32 + outshift + 32) << ")";
					return str.str();
				}
				void cxlcg32of96_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(lcg1); walker->handle(lcg2);
					if (!lcg2) lcg2 = 1;
				}
				uint16_t cxlcg16of96_varqual::raw16() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					lcg1 = (lcg1 ^ X) * M;
					uint64_t tmp = lcg2 * uint64_t(1579544716);
					lcg2 = uint32_t(tmp & 0x7FffFFff) + uint32_t(tmp >> 33) + 1;
					return uint16_t(lcg2) + uint16_t(lcg1 >> outshift);
				}
				std::string cxlcg16of96_varqual::get_name() const {
					std::ostringstream str;
					str << "cxlcg(16," << (16 + outshift + 32) << ")";
					return str.str();
				}
				void cxlcg16of96_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(lcg1); walker->handle(lcg2);
					if (!lcg2) lcg2 = 1;
				}
				uint8_t cxlcg8of96_varqual::raw8() {
					constexpr uint32_t X = 0xC74EAD55; //must end in 5 or D
					constexpr uint32_t M = 0x947E3DB3; //must end in 3 or B
					lcg1 = (lcg1 ^ X) * M;
					uint64_t tmp = lcg2 * uint64_t(1579544716);
					lcg2 = uint32_t(tmp & 0x7FffFFff) + uint32_t(tmp >> 33) + 1;
					return uint8_t(lcg2) + uint8_t(lcg1 >> outshift);
				}
				std::string cxlcg8of96_varqual::get_name() const {
					std::ostringstream str;
					str << "cxlcg(8," << (8 + outshift + 32) << ")";
					return str.str();
				}
				void cxlcg8of96_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(lcg1); walker->handle(lcg2);
					if (!lcg2) lcg2 = 1;
				}

				uint64_t cxm64_varqual::raw64() {
					const uint64_t K = 0x6595a395a1ec531b;
					uint64_t tmp = high >> 32;
					low += K;
					high += K + ((low < K) ? 1 : 0);
					tmp ^= high ^ 0;//(uint64_t)this;
					for (int i = 1; i < num_mult; i++) {
						tmp *= K;
						tmp ^= tmp >> 32;
					}
					tmp *= K;
					return tmp + low;
				}
				std::string cxm64_varqual::get_name() const {
					std::ostringstream str;
					str << "cxm" << num_mult << "n64";
					return str.str();
				}
				void cxm64_varqual::walk_state(StateWalkingObject* walker) {
					walker->handle(low);
					walker->handle(high);
					//walker->handle(num_mult);
				}


				uint32_t mo_Cmfr32::raw32() {
					state = ~(2911329625U*state); state = std::rotl(state,17);
					return state;
				}
				std::string mo_Cmfr32::get_name() const {return "mo_Cmfr32";}
				void mo_Cmfr32::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint32_t mo_Cmr32::raw32() {
					state = 4031235431U * state; state = std::rotl(state, 15);
					return state;
				}
				std::string mo_Cmr32::get_name() const { return "mo_Cmr32"; }
				void mo_Cmr32::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}
				uint32_t mo_Cmr32of64::raw32() {
					state = 38217494031235431ULL * state; state = std::rotl(state, 37);
					return uint32_t(state);
				}
				std::string mo_Cmr32of64::get_name() const { return "mo_Cmr32of64"; }
				void mo_Cmr32of64::walk_state(StateWalkingObject* walker) {
					walker->handle(state);
				}

				uint32_t murmlac32::raw32() {
					uint32_t tmp = state1;
					for (int i = 0; i < rounds; i++) {
						tmp *= 4031235431U;
						tmp ^= tmp >> 16;
					}
					state1 += state2;
					state2 = tmp;
					return state1;
				}
				std::string murmlac32::get_name() const {
					std::ostringstream str;
					str << "murmlac32(" << rounds << ")";
					return str.str();
				}
				void murmlac32::walk_state(StateWalkingObject* walker) {
					walker->handle(state1); walker->handle(state2);
				}

				uint64_t mulcr64::raw64() {
					uint64_t rv = a * count;
					a = std::rotl(a, 24) + b;
					count += 2;
					b = std::rotl(b, 37) ^ rv;
					return rv;
				}
				std::string mulcr64::get_name() const { return "mulcr64"; }
				void mulcr64::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(count);
					count |= 1;
				}
				uint32_t mulcr32::raw32() {
					uint32_t rv = a * 2911329625U;
					a = b ^ count++;
					b = std::rotl(b, 11) + rv;
					return rv;
				}
				std::string mulcr32::get_name() const { return "mulcr32"; }
				void mulcr32::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(count);
				}
				uint16_t mulcr16::raw16() {
					uint16_t rv = a * 2911329625U;
					a = b ^ count++;
					b = std::rotl(b, 6) + rv;
					return rv;
				}
				std::string mulcr16::get_name() const { return "mulcr16"; }
				void mulcr16::walk_state(StateWalkingObject* walker) {
					walker->handle(a);
					walker->handle(b);
					walker->handle(count);
				}
}

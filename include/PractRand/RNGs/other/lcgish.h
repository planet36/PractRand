#pragma once

#include "PractRand/rng_helpers.h"

/*
RNGs in the mediocre directory are not intended for real world use
only for research; as such they may get pretty sloppy in some areas

This set is of RNGs that:
1. use multiplication
2. don't use much indirection, flow control, variable shifts, etc
3. have only a few words of state
4. are likely to have easily detectable bias
*/

namespace PractRand::RNGs::Polymorphic::NotRecommended {
				//similar to the classic LCGs, but with a longer period
				class lcg16of32_extended : public vRNG16 {
					uint32_t state{}, add{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lcg32_extended : public vRNG32 {
					uint32_t state{}, add{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				//simple classic LCGs
				class lcg32of64_varqual : public vRNG32 {
					uint64_t state{};
					int outshift;
				public:
					explicit lcg32of64_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lcg16of64_varqual : public vRNG16 {
					uint64_t state{};
					int outshift;
				public:
					explicit lcg16of64_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lcg8of64_varqual : public vRNG8 {
					uint64_t state{};
					int outshift;
				public:
					explicit lcg8of64_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lcg32of128_varqual : public vRNG32 {
					uint64_t low{}, high{};
					int outshift;
				public:
					explicit lcg32of128_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lcg16of128_varqual : public vRNG16 {
					uint64_t low{}, high{};
					int outshift;
				public:
					explicit lcg16of128_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lcg8of128_varqual : public vRNG8 {
					uint64_t low{}, high{};
					int outshift;
				public:
					explicit lcg8of128_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				//some helpers:
				namespace NP2LCG_Helpers {
					template<int shift, int post_shift_multiplier, int multiplier, typename StateType, typename IntermediateType> class NearP2LCG {
					public:
						StateType state;
						NearP2LCG() : state(1) {}
						void advance() {
							if (sizeof(StateType) == sizeof(IntermediateType)) {
								state *= multiplier;
								state = (state >> shift) * post_shift_multiplier + (state & ((StateType(1) << shift) - 1));
								state = (state >> shift) * post_shift_multiplier + (state & ((StateType(1) << shift) - 1));
							}
							else {
								IntermediateType tmp = state;
								tmp *= multiplier;
								tmp = (tmp >> shift) * post_shift_multiplier + (tmp & ((IntermediateType(1) << shift) - 1));
								tmp = (tmp >> shift) * post_shift_multiplier + (tmp & ((IntermediateType(1) << shift) - 1));
								state = tmp;
							}
						}
						void sanitize() {
							while (state >= (IntermediateType(1) << shift)) {
								IntermediateType tmp = state;
								tmp = (tmp >> shift) * post_shift_multiplier + (tmp & ((IntermediateType(1) << shift) - 1));
								state = tmp;
							}
							if (state < post_shift_multiplier) state += (IntermediateType(1) << shift) - post_shift_multiplier;
						}
						uint64_t seed(uint64_t value) {
							const IntermediateType one_less_than_modulus = (IntermediateType(1) << shift) - post_shift_multiplier - 1;
							state = 1 + (value % one_less_than_modulus);
							sanitize();
							return value / one_less_than_modulus;
						}
					};
					using np2lcg_10 = NearP2LCG<10, 3, 177, uint32_t, uint32_t>;
					using np2lcg_11 = NearP2LCG<11, 9, 913, uint32_t, uint32_t>;
					using np2lcg_13 = NearP2LCG<13, 1, 2185, uint32_t, uint32_t>;
					using np2lcg_17 = NearP2LCG<17, 1, 8485, uint32_t, uint32_t>;
					using np2lcg_19 = NearP2LCG<19, 1, 5601, uint32_t, uint32_t>;
					using np2lcg_22 = NearP2LCG<22, 3, 916, uint32_t, uint32_t>;
					using np2lcg_24 = NearP2LCG<24, 3, 17880, uint32_t, uint64_t>;
					using np2lcg_26 = NearP2LCG<26, 5, 14791, uint32_t, uint64_t>;
					using np2lcg_29 = NearP2LCG<29, 3, 78944, uint32_t, uint64_t>;
					using np2lcg_31 = NearP2LCG<31, 1, 16807, uint32_t, uint64_t>;
					using np2lcg_33 = NearP2LCG<33, 9, 10349, uint64_t, uint64_t>;
					using np2lcg_36 = NearP2LCG<36, 5, 2027339, uint64_t, uint64_t>;
					using np2lcg_39 = NearP2LCG<39, 7, 42017, uint64_t, uint64_t>;
					using np2lcg_44 = NearP2LCG<44, 17, 89164, uint64_t, uint64_t>;
				}// 10, 11, 13, 17, 19, 22, 24, 26, 29, 31, 33, 36, 39, 44,
				/*
					45: 55
					46: 21
					47: 115
					48: 59
					49: 81
					50: 27
					51: 129
					52: 47
					53: 111
					54: 33
					55: 55 (cute)
					56: 5
					57: 13
				*/
				class np2clcg2_32 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_13 lcg_A;
					NP2LCG_Helpers::np2lcg_19 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_36 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_17 lcg_A;
					NP2LCG_Helpers::np2lcg_19 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_39 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_17 lcg_A;
					NP2LCG_Helpers::np2lcg_22 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_45 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_19 lcg_A;
					NP2LCG_Helpers::np2lcg_26 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_53 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_22 lcg_A;
					NP2LCG_Helpers::np2lcg_31 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_57 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_26 lcg_A;
					NP2LCG_Helpers::np2lcg_31 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_60 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_29 lcg_A;
					NP2LCG_Helpers::np2lcg_31 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_64 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_31 lcg_A;
					NP2LCG_Helpers::np2lcg_33 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_67 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_31 lcg_A;
					NP2LCG_Helpers::np2lcg_36 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg2_70 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_31 lcg_A;
					NP2LCG_Helpers::np2lcg_39 lcg_B;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class np2clcg3_40 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_10 lcg_A;
					NP2LCG_Helpers::np2lcg_13 lcg_B;
					NP2LCG_Helpers::np2lcg_17 lcg_C;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg3_49 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_13 lcg_A;
					NP2LCG_Helpers::np2lcg_17 lcg_B;
					NP2LCG_Helpers::np2lcg_19 lcg_C;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg3_58 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_17 lcg_A;
					NP2LCG_Helpers::np2lcg_19 lcg_B;
					NP2LCG_Helpers::np2lcg_22 lcg_C;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2clcg3_67 : public vRNG16 {
					NP2LCG_Helpers::np2lcg_19 lcg_A;
					NP2LCG_Helpers::np2lcg_22 lcg_B;
					NP2LCG_Helpers::np2lcg_26 lcg_C;
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class np2lcg32_varqual : public vRNG32 {//LCG is limited to 32-bit constants
					uint32_t x{};
					uint32_t m{}, a{}, c{};
				public:
					np2lcg32_varqual(uint32_t _m, uint32_t _a, uint32_t _c);
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2lcg16_varqual : public vRNG16 {//LCG is limited to 32-bit constants ; output is lowest 16 bits of LCG state
					uint32_t x{};
					uint32_t m{}, a{}, c{};// mm;
				public:
					np2lcg16_varqual(uint32_t _m, uint32_t _a, uint32_t _c);
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class np2lcg8_varqual : public vRNG8 {//as above, but output is lowest 8 bits
					uint32_t x{};
					uint32_t m{}, a{}, c{};// mm;
				public:
					np2lcg8_varqual(uint32_t _m, uint32_t _a, uint32_t _c);
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				//two LCGs combined
				class clcg8of95_varqual : public vRNG8 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit clcg8of95_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg16of95_varqual : public vRNG16 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit clcg16of95_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg32of95_varqual : public vRNG32 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit clcg32of95_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg8of108_varqual : public vRNG8 {
					uint64_t p2mlcg{};
					NP2LCG_Helpers::np2lcg_44 np2lcg;
					int outshift;
				public:
					static constexpr int NP2LCG_BITS = 44;
					explicit clcg8of108_varqual(int p2mlcg_discard_bits) : outshift(p2mlcg_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg16of108_varqual : public vRNG16 {
					uint64_t p2mlcg{};
					NP2LCG_Helpers::np2lcg_44 np2lcg;
					int outshift;
				public:
					static constexpr int NP2LCG_BITS = 44;
					explicit clcg16of108_varqual(int p2mlcg_discard_bits) : outshift(p2mlcg_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg32of108_varqual : public vRNG32 {
					uint64_t p2mlcg{};
					NP2LCG_Helpers::np2lcg_44 np2lcg;
					int outshift;
				public:
					static constexpr int NP2LCG_BITS = 44;
					explicit clcg32of108_varqual(int p2mlcg_discard_bits) : outshift(p2mlcg_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
#if 0
				class clcg8of96_varqual : public vRNG8 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit clcg8of96_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg16of96_varqual : public vRNG16 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit clcg16of96_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class clcg32of96_varqual : public vRNG32 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit clcg32of96_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
#endif
				//LCGs modified by suppressing the carries
				class xlcg32of64_varqual : public vRNG32 {
					uint64_t state{};
					int outshift;
				public:
					explicit xlcg32of64_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class xlcg16of64_varqual : public vRNG16 {
					uint64_t state{};
					int outshift;
				public:
					explicit xlcg16of64_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class xlcg8of64_varqual : public vRNG8 {
					uint64_t state{};
					int outshift;
				public:
					explicit xlcg8of64_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class xlcg32of128_varqual : public vRNG32 {
					uint64_t low{}, high{};
					int outshift;
				public:
					explicit xlcg32of128_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class xlcg16of128_varqual : public vRNG16 {
					uint64_t low{}, high{};
					int outshift;
				public:
					explicit xlcg16of128_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class xlcg8of128_varqual : public vRNG8 {
					uint64_t low{}, high{};
					int outshift;
				public:
					explicit xlcg8of128_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				//modified LCG combined with regular LCG
				class cxlcg8of96_varqual : public vRNG8 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit cxlcg8of96_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class cxlcg16of96_varqual : public vRNG16 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit cxlcg16of96_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class cxlcg32of96_varqual : public vRNG32 {
					uint64_t lcg1{};
					uint32_t lcg2{};
					int outshift;
				public:
					explicit cxlcg32of96_varqual(int lcg1_discard_bits) : outshift(lcg1_discard_bits) {}
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class pcg32 final : public vRNG32 {
					uint64_t state{0x853c49e6748fea9bULL}, inc{0xda3e39cb94b95bdbULL};
				public:
					pcg32() = default;
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void seed(uint64_t s, uint64_t seed_high) override;
					using vRNG::seed;
					void walk_state(StateWalkingObject*) override;
				};
				class pcg32_norot final : public vRNG32 {
					uint64_t state{0x853c49e6748fea9bULL}, inc{0xda3e39cb94b95bdbULL};
				public:
					pcg32_norot() = default;
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void seed(uint64_t s, uint64_t seed_high) override;
					using vRNG::seed;
					void walk_state(StateWalkingObject*) override;
				};
				class cmrg32of192 : public vRNG32 {//I originally encountered this under the name lecuyer3by2b
					//presumably by L'Ecuyer, I adjusted it slightly to output a full 32 bits (instead of ~31.9 bits)
					//it is a Combined Multiple Recursive Generator (the moduli are 2**32-209 and 2**32-22853)
					uint32_t n1m0{}, n1m1{}, n1m2{}, n2m0{}, n2m1{}, n2m2{};//why is one dimension zero-based and the other not?  no idea, it was that way in the code I based this off of
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void seed(uint64_t s, uint64_t seed_high) override;
					using vRNG::seed;
					void walk_state(StateWalkingObject*) override;
				};
				class xsh_lcg_bad final : public vRNG32 {//name was xorwowPlus, I changed it because I wasn't sure it actually qualified as an xorwow
					uint64_t lcg{}, x0{}, x1{}, x2{}, x3{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void seed(uint64_t s, uint64_t seed_high) override;// I also changed the seeding function, because the original permitted the bad all-zeroes state
					using vRNG::seed;
					void walk_state(StateWalkingObject*) override;
				};

				//large-state LCGs with very poor constants
				class bigbadlcg64X : public vRNG64 {
					static constexpr int MAX_N = 16;
					uint64_t state[MAX_N]{};
					int n;
				public:
					int discard_bits;
					int shift_i;
					int shift_b;
					uint64_t raw64() override;
					bigbadlcg64X(int discard_bits_, int shift_);
					//~bigbadlcgX();
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class bigbadlcg32X : public vRNG32 {
				public:
					bigbadlcg64X base_lcg;
					bigbadlcg32X(int discard_bits_, int shift_);
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class bigbadlcg16X : public vRNG16 {
				public:
					bigbadlcg64X base_lcg;
					bigbadlcg16X(int discard_bits_, int shift_);
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class bigbadlcg8X : public vRNG8 {
				public:
					bigbadlcg64X base_lcg;
					bigbadlcg8X(int discard_bits_, int shift_);
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
}

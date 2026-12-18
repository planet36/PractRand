#pragma once

#include "PractRand/rng_helpers.h"

/*
RNGs in the other directory (and the NotRecommended namespace) are not intended for real world use,
only for research; as such they may get pretty sloppy in some areas

This particular subset of them is RNGs that don't fit in to the other categories.
Most often this means use of multiplication in non-LCG-like ways, but it could mean a variety of other things too.
*/

namespace PractRand::RNGs::Polymorphic::NotRecommended {
				//
				class garthy16 : public vRNG16 {
					uint16_t value{}, scale{}, counter{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class garthy32 : public vRNG32 {
					uint32_t value{}, scale{}, counter{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				//both sides of the multiply are pseudo-random values in this RNG
				class binarymult16 : public vRNG16 {
					uint16_t a{}, b{}, c{}, d{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class binarymult32 : public vRNG32 {
					uint32_t a{}, b{}, c{}, d{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class mmr16 : public vRNG16 {
					uint16_t a{}, b{}, c{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mmr32 : public vRNG32 {
					uint32_t a{}, b{}, c{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				//uses multiplication, rightshifts, xors, that kind of stuff
				class rxmult16 : public vRNG16 {
					uint16_t a{}, b{}, c{}, d{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				//these are similar to my mwlac algorithm, but lower quality
				class multish2x64 : public vRNG64 {
					uint64_t a{}, b{};
					uint64_t raw64() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class multish3x32 : public vRNG32 {
					uint32_t a{}, b{}, c{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class multish4x16 : public vRNG16 {
					uint16_t a{}, b{}, c{}, d{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class mwrca16 : public vRNG16 {
					uint16_t a{}, b{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrca32 : public vRNG32 {
					uint32_t a{}, b{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrca64 : public vRNG64 {
					uint64_t a{}, b{};
					//uint64_t counter{};
					uint64_t raw64() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrcc16 : public vRNG16 {
					uint16_t a{}, b{}, counter{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrcc32 : public vRNG32 {
					uint32_t a{}, b{}, counter{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrcca16 : public vRNG16 {
					uint16_t a{}, b{}, counter{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrcca32 : public vRNG32 {
					uint32_t a{}, b{}, counter{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwrcca64 : public vRNG64 {
					uint64_t a{}, b{}, counter{};
					uint64_t raw64() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				//the 16 bit variant of the old version of my mwlac algorithm
				class old_mwlac16 : public vRNG16 {
					uint16_t a{}, b{}, c{}, d{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwlac_varA : public vRNG16 {
					uint16_t a{}, b{}, c{};//, d;
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwlac_varB : public vRNG16 {
					uint16_t a{}, b{}, c{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwlac_varC : public vRNG16 {
					uint16_t a{}, b{}, c{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwlac_varD : public vRNG16 {
					uint16_t a{}, b{}, c{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwlac_varE : public vRNG16 {
					uint16_t a{}, b{}, c{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mwlac_varF : public vRNG16 {
					uint16_t a{}, b{}, c{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};


				class mwc64x : public vRNG32 {
					uint64_t state{};
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class cxm64_varqual : public vRNG64 {
					uint64_t low{}, high{};
					int num_mult;
				public:
					explicit cxm64_varqual(int num_mult_) : num_mult(num_mult_) {}
					uint64_t raw64() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class mo_Cmfr32 : public vRNG32 {
					uint32_t state{};
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mo_Cmr32 : public vRNG32 {
					uint32_t state{};
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mo_Cmr32of64 : public vRNG32 {
					uint64_t state{};
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class murmlac32 : public vRNG32 {
					uint32_t state1{}, state2{};
					int rounds;
				public:
					uint32_t raw32() override;
					explicit murmlac32(int rounds_) : rounds(rounds_) {}
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				//multiplication (by a counter), rotate
				class mulcr64 : public vRNG64 {
					uint64_t a{}, b{}, count{};
					uint64_t raw64() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcr32 : public vRNG32 {
					uint32_t a{}, b{}, count{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcr16 : public vRNG16 {
					uint32_t a{}, b{}, count{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};

				class mulcrax8 : public vRNG8 {
					uint8_t a{}, b{}, count_low{}, count_high{};
					uint8_t raw8() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcrax16 : public vRNG16 {
					uint16_t a{}, b{}, count_low{}, count_high{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcrax32 : public vRNG32 {
					uint32_t a{}, b{}, count_low{}, count_high{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcrx16 : public vRNG16 {
					uint16_t a{}, count_low{}, count_high{};
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcrx32 : public vRNG32 {
					uint32_t a{}, count_low{}, count_high{};
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mulcrx64 : public vRNG64 {
					uint64_t a{}, count_low{}, count_high{};
					uint64_t raw64() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class varrotA : public vRNG16 {
					uint16_t a{}, b{}, c{}, counter{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class varrotB : public vRNG16 {
					uint16_t a{}, b{}, c{}, counter{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class varrotC : public vRNG32 {
					uint32_t a{}, b{}, c{};
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class varrotD : public vRNG16 {
					uint16_t a{}, b{}, c{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class varrotE : public vRNG16 {
					uint16_t a{}, b{}, c{}, counter{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class varrotF : public vRNG16 {
					uint16_t a{}, b{}, c{}, counter{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lxwm16 : public vRNG16 {
					uint16_t a{}, b{}, c{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class lxwm32 : public vRNG32 {
					uint32_t a{}, b{};
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
				class mrsf16 : public vRNG16 {
					uint16_t a{}, b{};
				public:
					uint16_t raw16() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
					void seed(uint64_t s, uint64_t seed_high) override;
					using vRNG::seed;
				};
				class hierarchyA : public vRNG32 {
					uint32_t a{}, b{}, c{};
					uint64_t top_a{}, top_b{}, top_c{};
					void set_frame();
				public:
					uint32_t raw32() override;
					[[nodiscard]] std::string get_name() const override;
					void walk_state(StateWalkingObject*) override;
				};
}

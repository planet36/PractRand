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
}

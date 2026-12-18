#include "PractRand/RNGs/arbee.h"
#include "PractRand/endian.h"
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

#include <bit>
#include <cstdint>
#include <string>

//raw:
void PractRand::RNGs::Raw::arbee::reset_entropy() {
	/*
	a = 1;
	b = 2;
	c = 3;
	d = 4;
	i = 0;
	for (int x = 0; x < 8; x++) raw64();
	//*/

	//skipping the math to just write the conclusion:

	a = 6297939664007638733ULL;
	b = 10847301951251065963ULL;
	c = 8760839667624891872ULL;
	d = 11710998636947437130ULL;
	i = 8;
}
uint64_t PractRand::RNGs::Raw::arbee::raw64() {
	// very loosely based upon the 3-rotate variation of the jsf64 algorithm

	// the original:
	/*
	uint64_t e = a - std::rotl(b,7);
	a = b ^ std::rotl(c, 13);
	b = c + std::rotl(d, 37);
	c = e + d;
	d = e + a;
	return d;//*/

	// modified slightly
	//  1. a counter was added to impose a minimum cycle length.  It probably won't ever matter in practice, but people like that, and it didn't hurt too much, and I wanted to do something to make sure zero states were fine anyway.
	//  2. I changed the subtraction to an addition instead.  That's better for LEA on x86, an in my experience subtraction isn't likely to help this sort of thing.  Really this change was mostly pointless though.
	//  3. shift constants were adjusted to maximize performance in -ttseed64 mode, as that most closely approximates what we want for add_entropy calls.  In order to make this feasible, I reduced the number of output skipped in seeding down to 5 for a first pass, then 6 once I had a number of candidates.  I didn't test all possibilities exhaustively though, just maybe a few hundred of the more likely-seeming triples.
	//			the resulting best shift triple was {21,39,28}, there was a tie for 2nd place between {13,5,34} and {43,24,29}, and a rough tie for 4th between {45,11,37} and {39,16,35}
	//*
	uint64_t e = a + std::rotl(b, 21);//21
	a = b ^ std::rotl(c, 39);//39
	b = c + std::rotl(d, 28);//28
	c = e + d + i++;
	d = e + a;
	return d;//*/
}
#if 0
void PractRand::RNGs::Raw::arbee::mix() {
	for (int x = 0; x < 12; x++) raw64();
	/*
		(# of outputs discarded) vs (log2 of # of seeds needed to detect interseed correlation)
			4 - 10-11
			5 - 15-16 5
			6 - 22-23 7
			7 - 34-35 12
	*/
}
void PractRand::RNGs::Raw::arbee::seed(uint64_t seed1, uint64_t seed2, uint64_t seed3, uint64_t seed4) {
	a = seed1;
	b = seed2;
	c = seed3;
	d = seed4;
	i = 1;
	mix();
}
#endif
void PractRand::RNGs::Raw::arbee::seed(uint64_t seed_low, uint64_t seed_high) {
	a = c = seed_low;
	b = d = seed_high;
	i = 0;
	for (int x = 0; x < 8; x++) raw64();//8
	/*
		(# of outputs discarded) vs (log2 of # of seeds needed to detect interseed correlation)
			2: 9
			3: 13
			4: 18
			5: 26
			6: >38
			outdated, redo
	*/
}
void PractRand::RNGs::Raw::arbee::seed(vRNG* rng) {
	uint64_t seed1 = rng->raw64();
	uint64_t seed2 = rng->raw64();
	seed(seed1, seed2);
}
void PractRand::RNGs::Raw::arbee::autoseed() {
	StateWalkingObject* walker = get_autoseeder(this);
	this->walk_state(walker);
	delete walker;
}
void PractRand::RNGs::Raw::arbee::walk_state(StateWalkingObject* walker) {
	walker->handle(a);
	walker->handle(b);
	walker->handle(c);
	walker->handle(d);
	walker->handle(i);
	if (walker->is_seeder()) i = 0;
}
void PractRand::RNGs::Raw::arbee::add_entropy_N(const void* _data, size_t length) {
	const auto* data = static_cast<const uint8_t*>(_data);
#if 0 // little-endian only
	//maybe add an ifdef to enable misaligned reads at compile time where appropriate?
/*	if (!(7 & reinterpret_cast<uint64_t>(data))) {
	//if (!(((unsigned long)data) & 7)) {
		while (length >= 8) {
			add_entropy64(*(uint64_t*)data);
			data += 8;
			length -= 8;
		}
	}
	else*/
#endif
	while (length >= 8) {
		auto in = uint64_t(*(data++));
		in |= uint64_t(*(data++)) << 8;
		in |= uint64_t(*(data++)) << 16;
		in |= uint64_t(*(data++)) << 24;
		in |= uint64_t(*(data++)) << 32;
		in |= uint64_t(*(data++)) << 40;
		in |= uint64_t(*(data++)) << 48;
		in |= uint64_t(*(data++)) << 56;
		add_entropy64(in);
		length -= 8;
	}
	if (length >= 4) {
		auto in = uint32_t(*(data++));
		in |= uint32_t(*(data++)) << 8;
		in |= uint32_t(*(data++)) << 16;
		in |= uint32_t(*(data++)) << 24;
		add_entropy32(in);
		length -= 4;
	}
	if (length >= 2) {
		auto in = uint16_t(*(data++));
		in |= uint16_t(*(data++)) << 8;
		add_entropy16(in);
		length -= 2;
	}
	if (length) add_entropy8(*data);
}
void PractRand::RNGs::Raw::arbee::add_entropy8(uint8_t value) {
	add_entropy16(value);
}
void PractRand::RNGs::Raw::arbee::add_entropy16(uint16_t value) {
	b ^= value;
	raw64();
}
void PractRand::RNGs::Raw::arbee::add_entropy32(uint32_t value) {
	b ^= value;
	d += value;
	raw64();
}
void PractRand::RNGs::Raw::arbee::add_entropy64(uint64_t value) {
	b ^= value;
	d += value;
	raw64();
	raw64();
}
void PractRand::RNGs::Raw::arbee::flush_buffers() {
	for (int x = 0; x < 7; x++) raw64();//7
}


//polymorphic:
uint64_t PractRand::RNGs::Polymorphic::arbee::get_flags() const {
	return FLAGS;
}
std::string PractRand::RNGs::Polymorphic::arbee::get_name() const {
	return {"arbee"};
}
uint8_t  PractRand::RNGs::Polymorphic::arbee::raw8 () {
	return uint8_t(implementation.raw64());
}
uint16_t PractRand::RNGs::Polymorphic::arbee::raw16() {
	return uint16_t(implementation.raw64());
}
uint32_t PractRand::RNGs::Polymorphic::arbee::raw32() {
	return uint32_t(implementation.raw64());
}
uint64_t PractRand::RNGs::Polymorphic::arbee::raw64() {
	return implementation.raw64();
}
void PractRand::RNGs::Polymorphic::arbee::add_entropy_N(const void* data, size_t length) {
	implementation.add_entropy_N(data, length);
}
void PractRand::RNGs::Polymorphic::arbee::add_entropy8 (uint8_t  value) {
	implementation.add_entropy8 (value);
}
void PractRand::RNGs::Polymorphic::arbee::add_entropy16(uint16_t value) {
	implementation.add_entropy16(value);
}
void PractRand::RNGs::Polymorphic::arbee::add_entropy32(uint32_t value) {
	implementation.add_entropy32(value);
}
void PractRand::RNGs::Polymorphic::arbee::add_entropy64(uint64_t value) {
	implementation.add_entropy64(value);
}
void PractRand::RNGs::Polymorphic::arbee::seed(uint64_t seed_low, uint64_t seed_high) {
	implementation.seed(seed_low, seed_high);
}
void PractRand::RNGs::Polymorphic::arbee::seed(vRNG* rng) {
	implementation.seed(rng);
}
#if 0
void PractRand::RNGs::Polymorphic::arbee::seed(uint64_t s1, uint64_t s2, uint64_t s3, uint64_t s4) {
	implementation.seed(s1, s2, s3, s4);
}
#endif
void PractRand::RNGs::Polymorphic::arbee::reset_entropy() {
	implementation.reset_entropy();
}
void PractRand::RNGs::Polymorphic::arbee::walk_state(StateWalkingObject* walker) {
	implementation.walk_state(walker);
}
void PractRand::RNGs::Polymorphic::arbee::flush_buffers() {
	implementation.flush_buffers();
}

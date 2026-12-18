#include "PractRand/RNGs/isaac32x256.h"
#include "PractRand/RNGs/isaac64x256.h"
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

#include <cstdint>
#include <cstring>
#include <string>

//polymorphic:
PRACTRAND_POLYMORPHIC_RNG_BASICS_C32(isaac32x256)
void PractRand::RNGs::Polymorphic::isaac32x256::seed(uint64_t seed_low, uint64_t seed_high) { implementation.seed(seed_low, seed_high); }
void PractRand::RNGs::Polymorphic::isaac32x256::seed(vRNG* seeder_rng) { implementation.seed(seeder_rng); }
void PractRand::RNGs::Polymorphic::isaac32x256::flush_buffers() { implementation.flush_buffers(); }
std::string PractRand::RNGs::Polymorphic::isaac32x256::get_name() const {return "isaac32x256";}

PRACTRAND_POLYMORPHIC_RNG_BASICS_C64(isaac64x256)
void PractRand::RNGs::Polymorphic::isaac64x256::seed(uint64_t seed_low, uint64_t seed_high) {implementation.seed(seed_low, seed_high);}
void PractRand::RNGs::Polymorphic::isaac64x256::seed(vRNG* seeder_rng) { implementation.seed(seeder_rng); }
void PractRand::RNGs::Polymorphic::isaac64x256::flush_buffers() { implementation.flush_buffers(); }
std::string PractRand::RNGs::Polymorphic::isaac64x256::get_name() const {return "isaac64x256";}

//raw:
PractRand::RNGs::Raw::isaac32x256::~isaac32x256() {explicit_bzero(this, sizeof(*this));}
PractRand::RNGs::Raw::isaac64x256::~isaac64x256() {explicit_bzero(this, sizeof(*this));}

[[gnu::always_inline]] static inline uint32_t ind32(const uint32_t* mm, uint32_t x, int size_L2) {
	return *reinterpret_cast<const uint32_t*>(reinterpret_cast<const uint8_t*>(mm) + (x & (((1<<size_L2)-1)<<2)));
}
[[gnu::always_inline]] static inline void rngstep32(uint32_t mix, uint32_t& a, uint32_t& b, const uint32_t* mm, uint32_t*& m, uint32_t*& m2, uint32_t*& r, int size_L2) {
	uint32_t x = *m;
	a = (a^mix) + *(m2++);
	uint32_t y = ind32(mm,x,size_L2) + a + b;
	*(m++) = y;
	b = ind32(mm,y>>size_L2,size_L2) + x;
	*(r++) = b;
}
void PractRand::RNGs::Raw::isaac32x256::_advance_state() {//do not change
	uint32_t *m = nullptr, *m2 = nullptr, *mend = nullptr, *r = nullptr;
	//uint32_t x = 0, y = 0;
	uint32_t* base = &state[0];
	//m = state;
	r = results;
	b += ++c;
	for (m = state, mend = m2 = m+(SIZE/2); m<mend; )
	{
		rngstep32( a<<13, a, b, base, m, m2, r, SIZE_L2);
		rngstep32( a>>6 , a, b, base, m, m2, r, SIZE_L2);
		rngstep32( a<<2 , a, b, base, m, m2, r, SIZE_L2);
		rngstep32( a>>16, a, b, base, m, m2, r, SIZE_L2);
	}
	for (m2 = state; m2<mend; )
	{
		rngstep32( a<<13, a, b, base, m, m2, r, SIZE_L2);
		rngstep32( a>>6 , a, b, base, m, m2, r, SIZE_L2);
		rngstep32( a<<2 , a, b, base, m, m2, r, SIZE_L2);
		rngstep32( a>>16, a, b, base, m, m2, r, SIZE_L2);
	}
	used = 0;
}
//uint32_t PractRand::RNGs::Raw::isaac32x256::raw32() {//LOCKED, do not change
//	if ( used >= SIZE ) _advance_state();
//	return results[used++];
//}
static void mix32x8(uint32_t t[8]) {
	uint32_t &a = t[0], &b = t[1], &c = t[2], &d = t[3];
	uint32_t &e = t[4], &f = t[5], &g = t[6], &h = t[7];
	a^=b<<11; d+=a; b+=c;
	b^=c>>2;  e+=b; c+=d;
	c^=d<<8;  f+=c; d+=e;
	d^=e>>16; g+=d; e+=f;
	e^=f<<10; h+=e; f+=g;
	f^=g>>4;  a+=f; g+=h;
	g^=h<<8;  b+=g; h+=a;
	h^=a>>9;  c+=h; a+=b;
}
void PractRand::RNGs::Raw::isaac32x256::_seed(bool flag) {//LOCKED, do not change
	//the reference seeding algorithm for ISAAC
	//not used directly by PractRand since it isn't a good match for any PractRand interface
	//but the visible seeding methods map to this
	uint32_t tmp[8];
	a = b = c = 0;
	for (auto& i : tmp) i = 0x9e3779b9UL;  // the golden ratio

	for (int i=0; i<4; ++i)          // scramble it
	{
		mix32x8(tmp);
	}

	if (flag) {
		// initialize using the contents of state[] as the seed
		// do a second pass to make all of the seed affect all of m
		for (int pass = 0; pass < 2; pass++) {
			for (int i=0; i<SIZE; i+=8) {
				for (int x = 0; x < 8; x++) tmp[x] += state[i+x];
				mix32x8(tmp);
				for (int x = 0; x < 8; x++) state[i+x] = tmp[x];
			}
		}
	}
	else {
		// fill in mm[] with messy stuff
		for (int i=0; i<SIZE; i+=8)
		{
			mix32x8(tmp);
			for (int x = 0; x < 8; x++) state[i+x] = tmp[x];
		}
	}

	used = SIZE;
}
void PractRand::RNGs::Raw::isaac32x256::seed(const uint32_t s[256]) {//LOCKED, do not change
	for (int i = 0; i < 256; i++) state[i] = s[i];
	_seed(true);
}
void PractRand::RNGs::Raw::isaac32x256::seed(uint64_t seed_low, uint64_t seed_high) {//LOCKED, do not change
	//changed in 0.85 to improve seeding quality
	//and to make it more similar to the reference seeding algorithm
	//(which can't be used directly since it takes a non-standard seed structure)
	//changed in 0.96 to expand seed to 128 bits - seeds less than 2**64 should still produce the same results
	state[0] = uint32_t(seed_low);
	state[1] = uint32_t(seed_low >> 32);
	state[2] = uint32_t(seed_high);
	state[3] = uint32_t(seed_high >> 32);
	for (int i = 4; i < SIZE; i++) state[i] = 0;
	_seed(true);
}
void PractRand::RNGs::Raw::isaac32x256::seed(vRNG* seeder_rng) {//LOCKED, do not change
	for (int i = 0; i < SIZE; i += 2) {
		state[i] = seeder_rng->raw32();
		state[i + 1] = 0;
	}
	_seed(true);
}
void PractRand::RNGs::Raw::isaac32x256::walk_state(StateWalkingObject* walker) {
	//LOCKED, do not change
	//exception - changed in 0.85 to fix broken seeding
	for (auto& i : state) walker->handle(i);
	walker->handle(a);
	walker->handle(b);
	walker->handle(c);
	if (walker->is_seeder()) { used = SIZE; }
	else {
		for (auto& result : results) walker->handle(result);
		walker->handle(used);
		if (used > SIZE) used = SIZE;
	}
}
void PractRand::RNGs::Raw::isaac32x256::self_test() {
	Raw::isaac32x256 rng{};
	rng.seed(0UL);
	uint64_t checksum = 0;
	for (int i = 0; i < 8192; i++) {
		checksum ^= checksum << 24;
		checksum ^= checksum >> 27;
		checksum += rng.raw32();
	}
	if (checksum != 0x3ff1d629d8878831ULL) issue_error("isaac32x256::self_test() failed");
}



[[gnu::always_inline]] static inline uint64_t ind64(const uint64_t* mm, uint64_t x, int size_L2) {
	return *reinterpret_cast<const uint64_t*>(reinterpret_cast<const uint8_t*>(mm) + (x & (((1<<size_L2)-1)<<3)));
}
[[gnu::always_inline]] static inline void rngstep64(uint64_t mix, uint64_t& a, uint64_t& b, const uint64_t* mm, uint64_t*& m, uint64_t*& m2, uint64_t*& r, int size_L2) {
	uint64_t x = *m;
	//Unlike rngstep32's, this mix already has a xored in, as in ISAAC-64's reference code.
	a = mix + *(m2++);
	uint64_t y = ind64(mm,x,size_L2) + a + b;
	*(m++) = y;
	b = ind64(mm,y>>size_L2,size_L2) + x;
	*(r++) = b;
}
void PractRand::RNGs::Raw::isaac64x256::_advance_state() {//do not change
	uint64_t *m = nullptr, *m2 = nullptr, *mend = nullptr, *r = nullptr;
	//uint64_t x = 0, y = 0;
	uint64_t* base = &state[0];
	//m = state;
	r = results;
	b += ++c;
	for (m = state, mend = m2 = m+(SIZE/2); m<mend; )
	{
		rngstep64(~(a^(a<<21)), a, b, base, m, m2, r, SIZE_L2);
		rngstep64(  a^(a>> 5) , a, b, base, m, m2, r, SIZE_L2);
		rngstep64(  a^(a<<12) , a, b, base, m, m2, r, SIZE_L2);
		rngstep64(  a^(a>>33) , a, b, base, m, m2, r, SIZE_L2);
	}
	for (m2 = state; m2<mend; )
	{
		rngstep64(~(a^(a<<21)), a, b, base, m, m2, r, SIZE_L2);
		rngstep64(  a^(a>> 5) , a, b, base, m, m2, r, SIZE_L2);
		rngstep64(  a^(a<<12) , a, b, base, m, m2, r, SIZE_L2);
		rngstep64(  a^(a>>33) , a, b, base, m, m2, r, SIZE_L2);
	}
	used = 0;
}
//uint64_t PractRand::RNGs::Raw::isaac64x256::raw64() {//LOCKED, do not change
//	if ( used >= SIZE ) _advance_state();
//	return results[used++];
//}
static void mix64x8(uint64_t t[8]) {
	uint64_t &a = t[0], &b = t[1], &c = t[2], &d = t[3];
	uint64_t &e = t[4], &f = t[5], &g = t[6], &h = t[7];
	a-=e; f^=h>>9;  h+=a;
	b-=f; g^=a<<9;  a+=b;
	c-=g; h^=b>>23; b+=c;
	d-=h; a^=c<<15; c+=d;
	e-=a; b^=d>>14; d+=e;
	f-=b; c^=e<<20; e+=f;
	g-=c; d^=f>>17; f+=g;
	h-=d; e^=g<<14; g+=h;
}
void PractRand::RNGs::Raw::isaac64x256::_seed(bool flag) {//LOCKED, do not change
	//the reference seeding algorithm for ISAAC64
	//not used directly by PractRand since it isn't a good match for any PractRand interface
	//but the visible seeding methods map to this
	uint64_t tmp[8];
	a = b = c = 0;
	for (auto& i : tmp) i = 0x9e3779b97f4a7c13ULL;  // the golden ratio

	for (int i=0; i<4; ++i)          // scramble it
	{
		mix64x8(tmp);
	}

	if (flag) {
		// initialize using the contents of state[] as the seed
		// do a second pass to make all of the seed affect all of m
		for (int pass = 0; pass < 2; pass++) {
			for (int i=0; i<SIZE; i+=8) {
				for (int x = 0; x < 8; x++) tmp[x] += state[i+x];
				mix64x8(tmp);
				for (int x = 0; x < 8; x++) state[i+x] = tmp[x];
			}
		}
	}
	else {
		// fill in mm[] with messy stuff
		for (int i=0; i<SIZE; i+=8)
		{
			mix64x8(tmp);
			for (int x = 0; x < 8; x++) state[i+x] = tmp[x];
		}
	}

	used = SIZE;
}
void PractRand::RNGs::Raw::isaac64x256::seed(const uint64_t s[256]) {//LOCKED, do not change
	for (int i = 0; i < 256; i++) state[i] = s[i];
	_seed(true);
}
void PractRand::RNGs::Raw::isaac64x256::seed(uint64_t seed_low, uint64_t seed_high) {//LOCKED, do not change
	//changed in 0.85 to improve seeding quality
	//changed in 0.96 to support 128 bit seeds (seeds that fit in 64 bits should still produce the same results)
	//and to make it more similar to the reference seeding algorithm
	//(which can't be used directly since it takes a non-standard seed structure)
	state[0] = seed_low;
	state[1] = seed_high;
	for (int i = 2; i < SIZE; i++) state[i] = 0;
	_seed(true);
}
void PractRand::RNGs::Raw::isaac64x256::seed(vRNG* seeder_rng) {//LOCKED, do not change
	for (int i = 0; i < SIZE; i += 2) {
		state[i] = seeder_rng->raw64();
		state[i + 1] = 0;
	}
	_seed(true);
}
void PractRand::RNGs::Raw::isaac64x256::walk_state(StateWalkingObject* walker) {
	//LOCKED, do not change
	//exception - changed in 0.85 to fix broken seeding
	for (auto& i : state) walker->handle(i);
	walker->handle(a);
	walker->handle(b);
	walker->handle(c);
	if (walker->is_seeder()) { used = SIZE; }
	else {
		for (auto& result : results) walker->handle(result);
		walker->handle(used);
		if (used > SIZE) used = SIZE;
	}
}
void PractRand::RNGs::Raw::isaac64x256::self_test() {
	//Bob Jenkins' isaac64.c seeds with all zeros, discards the first block of 256 results,
	//and prints the next 512.  These are the first two and the last of those.
	Raw::isaac64x256 rng{};
	rng.seed(uint64_t{0});
	for (int i = 0; i < 256; i++) rng.raw64();
	if (rng.raw64() != 0x12a8f216af9418c2ULL) issue_error("isaac64x256::self_test() failed");
	if (rng.raw64() != 0xd4490ad526f14431ULL) issue_error("isaac64x256::self_test() failed");
	for (int i = 2; i < 511; i++) rng.raw64();
	if (rng.raw64() != 0x001f837cc7350524ULL) issue_error("isaac64x256::self_test() failed");
}

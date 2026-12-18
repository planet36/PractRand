#include "PractRand/RNGs/hc256.h"
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

#include <bit>
#include <cstdint>
#include <cstring>
#include <string>

//polymorphic:
PRACTRAND_POLYMORPHIC_RNG_BASICS_C32(hc256)
std::string PractRand::RNGs::Polymorphic::hc256::get_name() const {return "hc256";}
void PractRand::RNGs::Polymorphic::hc256::flush_buffers() {implementation.flush_buffers();}
void PractRand::RNGs::Polymorphic::hc256::seed(uint64_t seed_low, uint64_t seed_high) {implementation.seed(seed_low, seed_high);}
void PractRand::RNGs::Polymorphic::hc256::seed(uint32_t key_and_iv[16]) { implementation.seed(key_and_iv); }
void PractRand::RNGs::Polymorphic::hc256::seed(vRNG* seeder_rng) { implementation.seed(seeder_rng); }

//raw:
PractRand::RNGs::Raw::hc256::~hc256() {explicit_bzero(this, sizeof(*this));}

uint32_t PractRand::RNGs::Raw::hc256::_h1(uint32_t x) const {
	return Q[static_cast<uint8_t>(x)] + Q[256 + static_cast<uint8_t>(x >> 8)] + Q[512 + static_cast<uint8_t>(x >> 16)] + Q[768 + static_cast<uint8_t>(x >> 24)];
}

uint32_t PractRand::RNGs::Raw::hc256::_h2(uint32_t x) const {
	return P[static_cast<uint8_t>(x)] + P[256 + static_cast<uint8_t>(x >> 8)] + P[512 + static_cast<uint8_t>(x >> 16)] + P[768 + static_cast<uint8_t>(x >> 24)];
}
void PractRand::RNGs::Raw::hc256::_step_A(uint32_t& u, uint32_t v, uint32_t& a, uint32_t b, uint32_t c, uint32_t d, uint32_t& m) const {
	uint32_t tem0 = std::rotr(v,23);
	uint32_t tem1 = std::rotr(c,10);
	uint32_t tem2 = (v ^ c) & 0x3ff;
	u += b+(tem0^tem1)+Q[tem2];
	a = u;
	m = _h1(d) ^ u;
}
void PractRand::RNGs::Raw::hc256::_step_B(uint32_t& u, uint32_t v, uint32_t& a, uint32_t b, uint32_t c, uint32_t d, uint32_t& m) const {
	uint32_t tem0 = std::rotr(v,23);
	uint32_t tem1 = std::rotr(c,10);
	uint32_t tem2 = (v ^ c) & 0x3ff;
	u += b+(tem0^tem1)+P[tem2];
	a = u;
	m = _h2(d) ^ u;
}

void PractRand::RNGs::Raw::hc256::_do_batch() {//do not change
	uint32_t* data = &outbuf[0];
	unsigned long cc = counter & 0x3ff;
	unsigned long end = (cc + OUTPUT_BUFFER_SIZE) & 0x3ff;

	if (counter < 1024) {
		while (cc != end) {
			_step_A(P[cc+0], P[cc+1], X[0], X[6], X[13],X[4], data[0]);
			_step_A(P[cc+1], P[cc+2], X[1], X[7], X[14],X[5], data[1]);
			_step_A(P[cc+2], P[cc+3], X[2], X[8], X[15],X[6], data[2]);
			_step_A(P[cc+3], P[cc+4], X[3], X[9], X[0], X[7], data[3]);
			_step_A(P[cc+4], P[cc+5], X[4], X[10],X[1], X[8], data[4]);
			_step_A(P[cc+5], P[cc+6], X[5], X[11],X[2], X[9], data[5]);
			_step_A(P[cc+6], P[cc+7], X[6], X[12],X[3], X[10],data[6]);
			_step_A(P[cc+7], P[cc+8], X[7], X[13],X[4], X[11],data[7]);
			_step_A(P[cc+8], P[cc+9], X[8], X[14],X[5], X[12],data[8]);
			_step_A(P[cc+9], P[cc+10],X[9], X[15],X[6], X[13],data[9]);
			_step_A(P[cc+10],P[cc+11],X[10],X[0], X[7], X[14],data[10]);
			_step_A(P[cc+11],P[cc+12],X[11],X[1], X[8], X[15],data[11]);
			_step_A(P[cc+12],P[cc+13],X[12],X[2], X[9], X[0], data[12]);
			_step_A(P[cc+13],P[cc+14],X[13],X[3], X[10],X[1], data[13]);
			_step_A(P[cc+14],P[cc+15],X[14],X[4], X[11],X[2], data[14]);
			uint32_t dd = (cc+16)&0x3ff;
			_step_A(P[cc+15],P[dd+0], X[15],X[5], X[12],X[3], data[15]);
			cc = dd;
			data += 16;
		}
	}
	else {
		while (cc != end) {
			_step_B(Q[cc+0], Q[cc+1], Y[0], Y[6], Y[13],Y[4], data[0]);
			_step_B(Q[cc+1], Q[cc+2], Y[1], Y[7], Y[14],Y[5], data[1]);
			_step_B(Q[cc+2], Q[cc+3], Y[2], Y[8], Y[15],Y[6], data[2]);
			_step_B(Q[cc+3], Q[cc+4], Y[3], Y[9], Y[0], Y[7], data[3]);
			_step_B(Q[cc+4], Q[cc+5], Y[4], Y[10],Y[1], Y[8], data[4]);
			_step_B(Q[cc+5], Q[cc+6], Y[5], Y[11],Y[2], Y[9], data[5]);
			_step_B(Q[cc+6], Q[cc+7], Y[6], Y[12],Y[3], Y[10],data[6]);
			_step_B(Q[cc+7], Q[cc+8], Y[7], Y[13],Y[4], Y[11],data[7]);
			_step_B(Q[cc+8], Q[cc+9], Y[8], Y[14],Y[5], Y[12],data[8]);
			_step_B(Q[cc+9], Q[cc+10],Y[9], Y[15],Y[6], Y[13],data[9]);
			_step_B(Q[cc+10],Q[cc+11],Y[10],Y[0], Y[7], Y[14],data[10]);
			_step_B(Q[cc+11],Q[cc+12],Y[11],Y[1], Y[8], Y[15],data[11]);
			_step_B(Q[cc+12],Q[cc+13],Y[12],Y[2], Y[9], Y[0], data[12]);
			_step_B(Q[cc+13],Q[cc+14],Y[13],Y[3], Y[10],Y[1], data[13]);
			_step_B(Q[cc+14],Q[cc+15],Y[14],Y[4], Y[11],Y[2], data[14]);
			uint32_t dd = (cc+16)&0x3ff;
			_step_B(Q[cc+15],Q[dd], Y[15],Y[5], Y[12],Y[3], data[15]);
			cc = dd;
			data += 16;
		}
	}
	counter = (counter + OUTPUT_BUFFER_SIZE) & 0x7ff;
	used = 0;
}
//uint32_t PractRand::RNGs::Raw::hc256::raw32() {//LOCKED, do not change
//	if (used < OUTPUT_BUFFER_SIZE) return outbuf[used++];
//	_do_batch();
//	return outbuf[used++];
//}
void PractRand::RNGs::Raw::hc256::seed(uint64_t seed_low, uint64_t seed_high) {//LOCKED, do not change
	//changed in v0.96, to support 128 bit seeds - if the upper 64 bits are all zeros that should yield the same result as before
	uint32_t seed_array[16];
	seed_array[0] = uint32_t(seed_low >> 0);
	seed_array[1] = uint32_t(seed_low >> 32);
	seed_array[2] = uint32_t(seed_high >> 0);
	seed_array[3] = uint32_t(seed_high >> 32);
	for (int i = 4; i < 16; i++) seed_array[i] = 0;
	seed(seed_array);
}
void PractRand::RNGs::Raw::hc256::seed(vRNG* seeder_rng) {//LOCKED, do not change
	uint32_t seed_array[16];
	for (auto& i : seed_array) i = seeder_rng->raw32();
	seed(seed_array);
}
void PractRand::RNGs::Raw::hc256::self_test() {
	Raw::hc256 rng{};
	uint32_t key_and_iv[16] = {0};
	rng.seed(key_and_iv);
	if (rng.raw32() != 0x8589075b) issue_error("hc256::self_test() failed");
	key_and_iv[8] = 1; rng.seed(key_and_iv); key_and_iv[8] = 0;
	if (rng.raw32() != 0xbfa2e2af) issue_error("hc256::self_test() failed");
	key_and_iv[0] = 0x55; rng.seed(key_and_iv); key_and_iv[0] = 0;
	if (rng.raw32() != 0xfe4a401c) issue_error("hc256::self_test() failed");
	rng.seed(key_and_iv);
	uint32_t checksums[16] = {0};
	for (int x = 0; x < 1<<16; x++) {
		for (auto& checksum : checksums) checksum ^= rng.raw32();
	}
	if (checksums[0] != 0xc6b6fb99) issue_error("hc256::self_test() failed");
	if (checksums[1] != 0xf2ae1440) issue_error("hc256::self_test() failed");
	if (checksums[2] != 0xa7d4ca34) issue_error("hc256::self_test() failed");
	if (checksums[15] != 0xa9c08937) issue_error("hc256::self_test() failed");
}

static constexpr uint32_t f1(uint32_t x) {return std::rotr(x,7) ^ std::rotr(x,18) ^ (x >> 3);}
static constexpr uint32_t f2(uint32_t x) {return std::rotr(x,17) ^ std::rotr(x,19) ^ (x >> 10);}
static constexpr uint32_t f(uint32_t a, uint32_t b, uint32_t c, uint32_t d) {return f2(a) + b + f1(c) + d;}
void PractRand::RNGs::Raw::hc256::_feedback_1(uint32_t& u, uint32_t v, uint32_t b, uint32_t c) const {
	uint32_t tem0 = std::rotr(v,23);
	uint32_t tem1 = std::rotr(c,10);
	uint32_t tem2 = (v ^ c) & 0x3ff;
	u += b+(tem0^tem1)+Q[tem2];
}
void PractRand::RNGs::Raw::hc256::_feedback_2(uint32_t& u, uint32_t v, uint32_t b, uint32_t c) const {
	uint32_t tem0 = std::rotr(v,23);
	uint32_t tem1 = std::rotr(c,10);
	uint32_t tem2 = (v ^ c) & 0x3ff;
	u += b+(tem0^tem1)+P[tem2];
}

void PractRand::RNGs::Raw::hc256::seed(const uint32_t key_and_iv[16]) {//LOCKED, do not change
	//LOCKED, do not change

	uint32_t i = 0,j = 0;
	//expand the key and iv into P and Q
	for (i = 0; i < 16; i++) P[i] = key_and_iv[i];
	for (i = 16; i < 512+16; i++)
		P[i] = f(P[i-2],P[i-7],P[i-15],P[i-16])+i;
	for (i = 0; i < 16; i++) P[i] = P[i+512];
	for (i = 16; i < 1024; i++)
		P[i] = f(P[i-2],P[i-7],P[i-15],P[i-16])+512+i;

	for (i = 0; i < 16; i++) Q[i] = P[1024-16+i];
	for (i = 16; i < 32; i++)
		Q[i] = f(Q[i-2],Q[i-7],Q[i-15],Q[i-16])+1520+i;
	for (i = 0; i < 16; i++) Q[i] = Q[i+16];
	for (i = 16; i < 1024;i++)
		Q[i] = f(Q[i-2],Q[i-7],Q[i-15],Q[i-16])+1536+i;

	//run the cipher 4096 steps without generating output
	for (i = 0; i < 2; i++) {
		for (j = 0; j < 10; j++)
			_feedback_1(P[j],P[j+1],P[(j-10)&0x3ff],P[(j-3)&0x3ff]);
		for (j = 10; j < 1023; j++)
			_feedback_1(P[j],P[j+1],P[j-10],P[j-3]);
		_feedback_1(P[1023],P[0],P[1013],P[1020]);
		for (j = 0; j < 10; j++)
			_feedback_2(Q[j],Q[j+1],Q[(j-10)&0x3ff],Q[(j-3)&0x3ff]);
		for (j = 10; j < 1023; j++)
			_feedback_2(Q[j],Q[j+1],Q[j-10],Q[j-3]);
		_feedback_2(Q[1023],Q[0],Q[1013],Q[1020]);
	}
	//initialize counter2048, and tables X and Y
	counter = 0;
	for (i = 0; i < 16; i++) X[i] = P[1024-16+i];
	for (i = 0; i < 16; i++) Y[i] = Q[1024-16+i];
	//initialize output buffer
	used = OUTPUT_BUFFER_SIZE;
}
void PractRand::RNGs::Raw::hc256::walk_state(StateWalkingObject* walker) {
	//LOCKED, do not change
	for (auto& i : P) walker->handle(i);
	for (auto& i : Q) walker->handle(i);
	walker->handle(counter);
	walker->handle(used);
	for (auto& i : outbuf) walker->handle(i);

	if (!(walker->get_properties() & StateWalkingObject::FLAG_READ_ONLY)) {
		if (used > OUTPUT_BUFFER_SIZE) used = OUTPUT_BUFFER_SIZE;
		counter &= 2047 & ~(OUTPUT_BUFFER_SIZE-1);
		//to do: verify that this is correct
		if (counter < 1024) {
			for (unsigned int i = 0; i < 16; i++) X[i] = P[(counter-16+i) & 1023];
			for (unsigned int i = 0; i < 16; i++) Y[i] = Q[1024-16+i];
		}
		else {
			for (unsigned int i = 0; i < 16; i++) X[i] = P[1024-16+i];
			for (unsigned int i = 0; i < 16; i++) Y[i] = Q[(counter-16+i) & 1023];
		}
	}
	if (walker->get_properties() & StateWalkingObject::FLAG_CLUMSY) {
		used = OUTPUT_BUFFER_SIZE;
	}
}

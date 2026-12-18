#include "PractRand/RNGs/sfc16.h"
#include "PractRand/RNGs/sfc32.h"
#include "PractRand/RNGs/sfc64.h"
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

#include <bit>
#include <cstdint>
#include <string>

//polymorphic:
PRACTRAND_POLYMORPHIC_RNG_BASICS_C64(sfc64)
void PractRand::RNGs::Polymorphic::sfc64::seed(uint64_t seed_low, uint64_t seed_high) {implementation.seed(seed_low, seed_high);}
void PractRand::RNGs::Polymorphic::sfc64::seed_fast(uint64_t s) {implementation.seed_fast(s);}
//void PractRand::RNGs::Polymorphic::sfc64::seed(uint64_t s1, uint64_t s2, uint64_t s3) {implementation.seed(s1,s2,s3);}
std::string PractRand::RNGs::Polymorphic::sfc64::get_name() const {return "sfc64";}

PRACTRAND_POLYMORPHIC_RNG_BASICS_C32(sfc32)
void PractRand::RNGs::Polymorphic::sfc32::seed(uint64_t seed_low, uint64_t seed_high) {implementation.seed(seed_low, seed_high);}
void PractRand::RNGs::Polymorphic::sfc32::seed_fast(uint64_t s) {implementation.seed_fast(s);}
//void PractRand::RNGs::Polymorphic::sfc32::seed(uint32_t s1, uint32_t s2, uint32_t s3) {implementation.seed(s1,s2,s3);}
std::string PractRand::RNGs::Polymorphic::sfc32::get_name() const {return "sfc32";}

PRACTRAND_POLYMORPHIC_RNG_BASICS_C16(sfc16)
void PractRand::RNGs::Polymorphic::sfc16::seed(uint64_t seed_low, uint64_t seed_high) {implementation.seed(seed_low, seed_high);}
void PractRand::RNGs::Polymorphic::sfc16::seed_fast(uint64_t s) {implementation.seed_fast(s);}
//void PractRand::RNGs::Polymorphic::sfc16::seed(uint16_t s1, uint16_t s2, uint16_t s3) {implementation.seed(s1,s2,s3);}
std::string PractRand::RNGs::Polymorphic::sfc16::get_name() const {return "sfc16";}

//raw:
uint16_t PractRand::RNGs::Raw::sfc16::raw16() {
	//good sets include {4,3,2},{6,5,2},{4,5,3},{6,5,3},{7,5,3}; older versions used {7,3,2}
	constexpr int BARREL_SHIFT = 6;
	constexpr int RSHIFT = 5;
	constexpr int LSHIFT = 3;
	uint16_t tmp = a + b + counter++;//49 / 8:30+ / 7:35 / 6:27 / 5:17
	a = b ^ (b >> RSHIFT);
	b = c + (c << LSHIFT);
	c = std::rotl(c, BARREL_SHIFT) + tmp;
	return tmp;
}
void PractRand::RNGs::Raw::sfc16::seed(uint64_t seed_low, [[maybe_unused]] uint64_t seed_high) {
	// only the lowest 48 bits of the 128 bit seed are used
	a = uint16_t(seed_low);
	b = uint16_t(seed_low >> 16);
	c = uint16_t(seed_low >> 32);
	counter = 1;
	for (int i = 0; i < 10; i++) raw16();//10
/*
	outdated - when this was made, counter was seeded too to allow 64 bit seeds
_				e0f0	e0f1	e0f2		e1f0	e1f1	e1f2	732	632	532	432	332	832	932	A32	433	633	343	443	543	643	743	843	943	242	342	442	542	642	742	842	942	344	544	644	744	252	352	452	552	652	752	852	952	253	353	453	553	653	753	853	953
sfc	16	5		?		?		?			?		14		?		17	15	14	15	14	14	14	14																																		14
sfc	16	6		?		?		?			?		25		?		20	22	17	25	22	18	19	17	20	20	21	22	22	21	20	20	19	22	23	23	23	22	23	19	21	20	20	21	20	25	21	23	26	26	24	22	21	25	24	27	22	25	27	23	22
sfc 16  7		?		?		?			?		33		?		26	29	29	29	24	24	28	25	24	24	28	29	29	32	30	27	27	23	27	29	29	26	28	23	26	26	23	27	24-	27	26	30	29	31	31	26	28	27	30	31	31	33	31	26	30
sfc 16  8		?		?		?			?		37+		?		32	35	33	38?										33																				37?								37+			.
_													47,50,53,56			*		**			.				.	*	*	**	*	.			*	*	*	.	*		.			.		*	.	**	**	***	**	.	.	*	**	***	**	***	***	.	*
_																	78	86	79	92?										86																				94?								95+			.
_		8/10/10
*/
}
void PractRand::RNGs::Raw::sfc16::seed_fast(uint64_t s) {
	a = uint16_t(s);
	b = uint16_t(s >> 16);
	c = uint16_t(s >> 32);
	counter = 1;
	for (int i = 0; i < 8; i++) raw16();
}
#if 0
void PractRand::RNGs::Raw::sfc16::seed(uint16_t s1, uint16_t s2, uint16_t s3) {
	a = s1;
	b = s2;
	c = s3;
	counter = 1;
	for (int i = 0; i < 10; i++) raw16();
}
#endif
void PractRand::RNGs::Raw::sfc16::walk_state(StateWalkingObject* walker) {
	walker->handle(a);
	walker->handle(b);
	walker->handle(c);
	walker->handle(counter);
}
uint32_t PractRand::RNGs::Raw::sfc32::raw32() {
	//good sets include {21,9,3},{15,8,3}; older versions used {25,8,3} which wasn't as good
	constexpr int BARREL_SHIFT = 21;
	constexpr int RSHIFT = 9;
	constexpr int LSHIFT = 3;
	uint32_t tmp = a + b + counter++;
	a = b ^ (b >> RSHIFT);
	b = c + (c << LSHIFT);
	c = std::rotl(c, BARREL_SHIFT) + tmp;
	return tmp;
}
void PractRand::RNGs::Raw::sfc32::seed(uint64_t seed_low, uint64_t seed_high) {
	a = uint32_t(seed_low >> 0);
	b = uint32_t(seed_low >> 32);
	c = uint32_t(seed_high >> 0);
	b ^= a; c ^= a;//a gets mixed in the slowest
	counter = 1;
	for (int i = 0; i < 12; i++) raw32();//12
}
void PractRand::RNGs::Raw::sfc32::seed_fast(uint64_t s) {
	a = 0;
	b = uint32_t(s >> 0);
	c = uint32_t(s >> 32);
	counter = 1;
	for (int i = 0; i < 8; i++) raw32();//8
}
#if 0
void PractRand::RNGs::Raw::sfc32::seed(uint32_t s1, uint32_t s2, uint32_t s3) {
	a = s1;
	b = s2;
	c = s3;
	counter = 1;
	for (int i = 0; i < 15; i++) raw32();
}
#endif
void PractRand::RNGs::Raw::sfc32::walk_state(StateWalkingObject* walker) {
	walker->handle(a);
	walker->handle(b);
	walker->handle(c);
	walker->handle(counter);
}
uint64_t PractRand::RNGs::Raw::sfc64::raw64() {
	//good sets include {24,11,3},{25,12,3},{},{} ; older versions used {25,12,3}, which is decent
	constexpr int BARREL_SHIFT = 24;
	constexpr int RSHIFT = 11;
	constexpr int LSHIFT = 3;
	uint64_t tmp = a + b + counter++;
	a = b ^ (b >> RSHIFT);
	b = c + (c << LSHIFT);
	c = std::rotl(c, BARREL_SHIFT) + tmp;
	return tmp;
}
void PractRand::RNGs::Raw::sfc64::seed(uint64_t seed_low, uint64_t seed_high) {
	a = seed_low;
	b = seed_high;
	c = ~a ^ b;
	counter = 1;
	for (int i = 0; i < 8; i++) raw64();//12
	//16 outputs skipped - sfc64 is held to a higher standards for seeding than sfc32 because it is rated for more parallel scenarios
	//no wait, it's rated the same as sfc32, there's no reason for 16 rounds, stick to 12
/*
_				X,12,3					X,11,3								X,13,3					24,X,3						40,18,3	21,X,3
_				25	23	21	10	37	46	10	16	21	22	24	25	36	37	46	10	30	44	45	46	47	8	9	10	11	27	29	30			5
sfc	64	5		14	14	13	9	13	12	9	9	14	13	14	13	13	14	13	9	9	11	13	13	9	13	14	14	.	12	11	10	9		11
sfc	64	6		18	17	17	18	19	17	17	17	19	18	16	17	16	18	17	17	19	17	16	15	15	16	15	17	.	15	15	16	18		13
sfc 64	7		20	24	24	19	20	26	20	19	27	25	25	27	21	21	27	19	21	21	26	28	24	25	28	27	.	21	23	22	22		16
sfc 64	8													39	27	34	33	26	34	30	34	36	31	36	34	36	.	28	25	29	30		21
_															83	64	73	77	62	74	68	76	79	70	77	77	80	.	64	63	67	70		50

and this is from before switching to 128 bit seeds:
_				X,12,3					X,11,3								X,13,3					24,X,3						40,18,3	21,X,3
_				25	23	21	10	37	46	10	16	21	22	24	25	36	37	46	10	30	44	45	46	47	8	9	10	11	27	29	30			5
sfc	64	5		13	14	12	9	13	13	9	12	13	12	14	14	12	12	13	9	14	13	14	13	12	12	13	14	.	12	13	13	13	.
sfc	64	6		18	18	18	18	19	17	18	18	20	14	16	16	18	19	16	16	17	18	17	17	14	14	13	14	.	17	17	15	18	.
sfc 64	7		25	26	26	25	26	27	27	26	26	27	29	25	25	28	25	25	26	27	26	26	25	27	25	25	.	25	26	25	28	.
sfc 64	8		40	36	37	22	29	32	22	31	37	40	41	36	33	30	41	21	42						37		.				*	.
_				83	80	81	65	74	76	67	75	83	81	86	77	76	77	82	62	85						75		.					.
_				.								.		*				.		*
_		8/12/18
*/
}
void PractRand::RNGs::Raw::sfc64::seed_fast(uint64_t s) {
	a = b = c = s;
	counter = 1;
	for (int i = 0; i < 8; i++) raw64();
}
#if 0
void PractRand::RNGs::Raw::sfc64::seed(uint64_t s1, uint64_t s2, uint64_t s3) {
	a = s1;
	b = s2;
	c = s3;
	counter = 1;
	for (int i = 0; i < 18; i++) raw64();
}
#endif
void PractRand::RNGs::Raw::sfc64::walk_state(StateWalkingObject* walker) {
	walker->handle(a);
	walker->handle(b);
	walker->handle(c);
	walker->handle(counter);
}



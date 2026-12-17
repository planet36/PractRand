#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <ctime>
//#include <string>
#include <cstring>
#include <print>
#include <sstream>
//#include <map>
//#include <vector>
//#include <list>
//#include <map>


//master header, includes everything in PractRand for both
//  practical usage and research...
//  EXCEPT it does not include specific algorithms
#include "PractRand.h"


/*
	Take a bunch of RNG algorithms, measure how fast they are.
	The RNGs include all the PractRand recommended RNGs plus a few candidates
		implemented here.  The non-recommended RNGs from the "other" directory are
		not included, as they are implemented in a fashion that is not intended for
		high performance, only for easy testing.
*/


#include "PractRand/RNGs/all.h"
//#include "PractRand/RNGs/rarns16.h"
//#include "PractRand/RNGs/rarns32.h"
//#include "PractRand/RNGs/rarns64.h"
#include "PractRand/RNGs/other/mt19937.h"

#include <x86intrin.h>
using namespace PractRand;
#include "Candidate_RNGs.h"
#include "dummy_rng.h"
#include "measure_RNG_performance.h"

PractRand::RNGs::Polymorphic::arbee known_good(SEED_AUTO);

template<typename RNG>
double benchmark_seeding(/*PractRand::RNGs::vRNG *rng*/) {
	//no real point to benchmarking non-polymorphic RNGs - seeding is sufficiently slow that the overhead will be insignificant
	RNG _rng(PractRand::SEED_AUTO);
	PractRand::RNGs::vRNG* rng = &_rng;
	constexpr int NUM_CLOCKS_TO_TEST = 1 + int(CLOCKS_PER_SEC * 0.3 + 0.5);
	PractRand::RNGs::LightWeight::sfc64 known_fast(13);
	int clock0 = clock();
	int clock1, clock2;
	while ((clock1 = clock()) == clock0) ;

	uint64_t sum = 0;
	int j = 0;
	do {
		rng->seed(known_fast.raw64());
		sum += rng->raw32();
		j++;
	} while ((clock2=clock())-clock1 < NUM_CLOCKS_TO_TEST);

	double delta = (clock2 - clock1) / double(CLOCKS_PER_SEC);//seconds
	double amount = j * 1;//seedings
	double rate = amount / delta;

	//just to make very sure that some smart compiler won't optimize everything away:
	if (sum == 0) std::print("unlikely!");

	return rate;
}

void benchmark_RNG_speeds() {
	constexpr int DURATION_IN_CLOCK_TICKS = int(CLOCKS_PER_SEC * 0.9) + 1;
//#define PERF(RNG) printf("  %5.3f GB/s  :  %5.3f GB/s  :  %s\n", measure_RNG_performance< PractRand::RNGs::LightWeight:: RNG >()/1024, measure_RNG_performance<PractRand::RNGs::Polymorphic:: RNG >()/1024, #RNG );
#define PERF(RNG) std::println(" {:6.3f} GB/s  :  {:5.3f} GB/s  :{:7.0f} KHz  :  {}", measure_RNG_performance< PractRand::RNGs::LightWeight:: RNG >(DURATION_IN_CLOCK_TICKS)/1024, measure_RNG_performance<PractRand::RNGs::Polymorphic:: RNG >(DURATION_IN_CLOCK_TICKS)/1024, benchmark_seeding<PractRand::RNGs::Polymorphic:: RNG >()/1000, #RNG );
//#define PERF_POLYMORPHIC_ONLY(RNG) printf("  ----- GB/s  :  %5.3f GB/s  :  %s\n", measure_RNG_performance<PractRand::RNGs::Polymorphic:: RNG >()/1024, #RNG );
#define PERF_POLYMORPHIC_ONLY(RNG) std::println("  ----- GB/s  :  {:5.3f} GB/s  :{:7.0f} KHz  :  {}", measure_RNG_performance<PractRand::RNGs::Polymorphic:: RNG >(DURATION_IN_CLOCK_TICKS)/1024, benchmark_seeding<PractRand::RNGs::Polymorphic:: RNG >()/1000, #RNG );
#define PERF_CANIDATE(rng) { typedef Candidates:: raw_ ## rng RawRNG;typedef Candidates:: polymorphic_ ## rng PolymorphicRNG; const char* name = #rng ; std::println("  {:5.3f} GB/s  :  {:5.3f} GB/s  :{:7.0f} KHz  :  {}", measure_RNG_performance< PractRand::RNGs::Adaptors::RAW_TO_LIGHT_WEIGHT_RNG< RawRNG > >(DURATION_IN_CLOCK_TICKS)/1024, measure_RNG_performance<PolymorphicRNG>(DURATION_IN_CLOCK_TICKS)/1024, benchmark_seeding<PolymorphicRNG>()/1000, name ); }
#define PERF_CHACHA(RNG,ROUNDS) { PractRand::RNGs::LightWeight::RNG light_rng(PractRand::SEED_AUTO); PractRand::RNGs::Polymorphic::RNG poly_rng(PractRand::SEED_AUTO); light_rng.set_rounds(ROUNDS); poly_rng.set_rounds(ROUNDS); std::println("  {:5.3f} GB/s  :  {:5.3f} GB/s  :{:7.0f} KHz  :  {}({})", _measure_RNG_performance_32(&light_rng,DURATION_IN_CLOCK_TICKS)/1024, _measure_RNG_performance_32(&poly_rng,DURATION_IN_CLOCK_TICKS)/1024, benchmark_seeding<PractRand::RNGs::Polymorphic:: RNG >()/1000, #RNG, ROUNDS );}
#define PERF_DUMMY() { std::println("  ----- GB/s  :  {:5.3f} GB/s  :{:7.0f} KHz  :  {}", measure_RNG_performance<dummy_rng>(DURATION_IN_CLOCK_TICKS)/1024, benchmark_seeding<dummy_rng >()/1000, "dummy_rng" ); }
//	printf("  light-weight   polymorphic    name\n");
	std::println("  light-weight   polymorphic    seeding       name");
	std::println("small fast 64-bit RNGs:");
	PERF(jsf64);
	PERF(sfc64);
	PERF(mrsf64);
	PERF(mrc64);
	std::println("small fast 32-bit RNGs:");
	PERF(jsf32);
	PERF(sfc32);
	PERF(mrsf32);
	PERF(mrc32);
	std::println("dummy RNG: (varies / experimental / whatever)");
	PERF_DUMMY()
	std::println("random access RNGs:");
	//PERF(lcg64of128);
	//PERF(xsm32);
	//PERF(xsm64);
	//PERF(rarns16);
	//PERF(rarns32);
	//PERF(rarns64);
	PERF_CHACHA(chacha, 4);
	PERF_CHACHA(chacha, 8);
	PERF_CHACHA(salsa, 8);
	std::println("entropy pooling RNGs:");
	PERF(arbee);
	PERF_POLYMORPHIC_ONLY(sha2_based_pool);
	std::println("crypto / high quality RNGs:");
	PERF(hc256);
	PERF(trivium);
	PERF(isaac32x256);
	PERF(isaac64x256);
	PERF(efiix32x48);
	PERF(efiix64x48);
	PERF_CHACHA(chacha, 8);
	PERF_CHACHA(chacha, 12);
	PERF_CHACHA(chacha, 20);
	PERF_CHACHA(salsa, 12);
	PERF_CHACHA(salsa, 20);
	//printf("popular RNGs:\n");
	//PERF_POLYMORPHIC_ONLY(NotRecommended::mt19937)
	std::println("16 bit variants:");
	PERF(sfc16);
	PERF(mrc16);
	PERF(efiix16x48);
	//PERF(xsm16);
	std::println("8 bit variants:");
	PERF(efiix8min);
	PERF(efiix8x48);
	/*printf("candidate RNGs: (not recommended, but almost)\n");
	PERF_CANIDATE(siphash);
	PERF_CANIDATE(VeryFast32)
	PERF_CANIDATE(VeryFast64)
	PERF_CANIDATE(sfc_alternative32)
	PERF_CANIDATE(sfc_alternative64)
	PERF_CANIDATE(ranrot_variant32)
	PERF_CANIDATE(ranrot_variant64)
	printf("16 & 8 bit candidate RNGs: (not recommended, but almost)\n");
	PERF_CANIDATE(VeryFast16)
	PERF_CANIDATE(ranrot_variant16)
	PERF_CANIDATE(ranrot_variant8)
	PERF_CANIDATE(sfc_alternative16)
	//	PERF_CANIDATE(mcx32)
//	PERF_CANIDATE(mcx64)
	*/
#undef PERF
#undef PERF_CANIDATE
#undef PERF_POLYMORPHIC_ONLY
}
union DataBlock {
	static constexpr int SIZE_L2 = 10;
	static constexpr int SIZE = 1<<SIZE_L2;
	uint8_t  as8 [SIZE  ];
	uint16_t as16[SIZE/2];
	uint32_t as32[SIZE/4];
	uint64_t as64[SIZE/8];
};
#define DECLARE_EP_BENCH_FUNC(bits) double benchmark_entropy_pool_ ## bits (PractRand::RNGs::vRNG& entropy_pool, DataBlock* data) {\
	constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * .15) + 1;\
	int clock0 = clock();\
	int clock1, clock2;\
	while ((clock1 = clock()) == clock0) ;\
	int j = 0;\
	do {\
		for (int i = 0; i < DataBlock::SIZE*8 / bits; i++) entropy_pool.add_entropy ## bits (data->as ## bits [i]);\
		j++;\
	} while ((clock2=clock())-clock1 < NUM_CLOCKS_TO_TEST);\
	double delta = (clock2 - clock1) / double(CLOCKS_PER_SEC);\
	double amount = j / 1024.0;\
	double rate = amount / delta;\
	entropy_pool.flush_buffers();\
	uint64_t a = entropy_pool.raw64() & entropy_pool.raw64();\
	if (a == 0) std::print("unlikely!");\
	return rate;\
}
DECLARE_EP_BENCH_FUNC(8)
DECLARE_EP_BENCH_FUNC(16)
DECLARE_EP_BENCH_FUNC(32)
DECLARE_EP_BENCH_FUNC(64)
double benchmark_entropy_pool_N (PractRand::RNGs::vRNG& entropy_pool, DataBlock* data) {\
	constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * .15) + 1;
	int clock0 = clock();
	int clock1, clock2;
	while ((clock1 = clock()) == clock0) ;
	int j = 0;
	do {
		entropy_pool.add_entropy_N (&data->as8[0], DataBlock::SIZE);
		j++;
	} while ((clock2=clock())-clock1 < NUM_CLOCKS_TO_TEST);
	double delta = (clock2 - clock1) / double(CLOCKS_PER_SEC);
	double amount = j / 1024.0;
	double rate = amount / delta;
	entropy_pool.flush_buffers();
	uint64_t a = entropy_pool.raw64() & entropy_pool.raw64();
	if (a == 0) std::print("unlikely!");
	return rate;
}
void benchmark_random_access_rngs() {
	//constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * .15) + 1;
	RNGs::Polymorphic::isaac64x256 rng(PractRand::SEED_AUTO);
	DataBlock data;
	for (unsigned int i = 0; i < DataBlock::SIZE / sizeof(uint64_t); i++) data.as64[i] = rng.raw64();
	RNGs::Polymorphic::arbee poly_arbee;
	RNGs::Polymorphic::sha2_based_pool sha2_based;
#define POLYPERF(a) {std::println("  {}", a.get_name() ); std::println("    add_entropy8  :{:6.1f} MB/s\n    add_entropy16 :{:6.1f} MB/s\n    add_entropy32 :{:6.1f} MB/s\n    add_entropy64 :{:6.1f} MB/s\n    add_entropy_N :{:6.1f} MB/s", benchmark_entropy_pool_8(a, &data), benchmark_entropy_pool_16(a, &data), benchmark_entropy_pool_32(a, &data), benchmark_entropy_pool_64(a, &data), benchmark_entropy_pool_N(a, &data));}
	POLYPERF(poly_arbee)
	POLYPERF(sha2_based)
}
void benchmark_entropy_pool_input() {
	//constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * .15) + 1;
	RNGs::Polymorphic::isaac64x256 rng(PractRand::SEED_AUTO);
	DataBlock data;
	for (unsigned int i = 0; i < DataBlock::SIZE / sizeof(uint64_t); i++) data.as64[i] = rng.raw64();
	RNGs::Polymorphic::arbee poly_arbee;
	RNGs::Polymorphic::sha2_based_pool sha2_based;
#define POLYPERF(a) {std::println("  {}", a.get_name() ); std::println("    add_entropy8  :{:6.1f} MB/s\n    add_entropy16 :{:6.1f} MB/s\n    add_entropy32 :{:6.1f} MB/s\n    add_entropy64 :{:6.1f} MB/s\n    add_entropy_N :{:6.1f} MB/s", benchmark_entropy_pool_8(a, &data), benchmark_entropy_pool_16(a, &data), benchmark_entropy_pool_32(a, &data), benchmark_entropy_pool_64(a, &data), benchmark_entropy_pool_N(a, &data));}
	POLYPERF(poly_arbee)
	POLYPERF(sha2_based)
}

const char* get_exec_name(const char* argv0) {
	const char* p = std::strpbrk(argv0, "/\\");
	if (p) return get_exec_name(p + 1);
	else return argv0;
}

int main(int argc, char** argv) {
	PractRand::initialize_PractRand();
//	PractRand::self_test_PractRand();

	if (argc > 1) {
		const char* name = get_exec_name(argv[0]);
		if (!std::strcmp(argv[1], "-version") || !std::strcmp(argv[1], "--version") || !std::strcmp(argv[1], "-v")) {
			std::println("{} version {}", name, PractRand::version_str);
			// arbitrarily declaring the version number of RNG_benchmark to match the version number of PractRand
			std::println("Benchmarks all current recommended PRNGs in PractRand.");
			//           12345678901234567890123456789012345678901234567890123456789012345678901234567890
			std::exit(0);
		}
		std::println("usage: {}    (benchmarks all recommended PRNGs)", name);
		std::println("or: {} --help    (displays this message)", name);
		std::println("or: {} --version    (displays version information)", name);
		std::exit(0);
	}

	std::println("Random number generation speeds:");
	benchmark_RNG_speeds();
	std::println("");
	std::println("Entropy pool input speeds:");
	benchmark_entropy_pool_input();
	std::println("");

	return 0;
}

#pragma once

#include "PractRand/rng_basics.h"

#include <ctime>
#include <print>

//template<typename RNG> double measure_RNG_performance();
//returns megabytes per second, of calls to raw64() on 64 bit RNGs or raw32 on other RNGs

template<typename RNG> double _measure_RNG_performance_16(RNG* rng, int duration) {
	//constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * .8) + 1;
	//RAW_RNG rng(PractRand::SEED_AUTO);
	uint16_t buffy[1024];
	int clock0 = clock();
	int clock1, clock2;
	while ((clock1 = clock()) == clock0) ;
	int j = 0;
	do {
		for (int i = 0; i < 1024; i++) buffy[i] = rng->raw16();
		j++;
	} while ((clock2=clock())-clock1 < duration);

	double delta = (clock2 - clock1) / double(CLOCKS_PER_SEC);//seconds
	double amount = j / 256.0;//megabytes
	double rate = amount / delta;

	//just to make very sure that some smart compiler won't optimize everything away:
	uint16_t a = 0;
	for (int i = 0; i < 1024; i++) a |= buffy[i];
	if (a == 0) std::print("unlikely!");

	return rate;
}
template<typename RNG> double _measure_RNG_performance_32(RNG* rng, int duration) {
	//constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * 0.8) + 1;
	//RAW_RNG rng(PractRand::SEED_AUTO);
	uint32_t buffy[1024] = {0};
	int clock0 = clock();
	int clock1, clock2;
	while ((clock1 = clock()) == clock0) ;
	int j = 0;
	do {
		for (int i = 0; i < 1024; i++) buffy[i] = rng->raw32();
		j++;
	} while ((clock2=clock())-clock1 < duration);

	double delta = (clock2 - clock1) / double(CLOCKS_PER_SEC);//seconds
	double amount = j / 256.0;//megabytes
	double rate = amount / delta;

	//just to make very sure that some smart compiler won't optimize everything away:
	uint32_t a = 0;
	for (int i = 0; i < 1024; i++) a |= buffy[i];
	if (a == 0) std::print("unlikely!");

	return rate;
}
template<typename RNG> double _measure_RNG_performance_64(RNG* rng, int duration) {
	//constexpr int NUM_CLOCKS_TO_TEST = int(CLOCKS_PER_SEC * 0.8) + 1;
	//RAW_RNG rng(PractRand::SEED_AUTO);
	uint64_t buffy[1024] = {0};
	int clock0 = clock();
	int clock1, clock2;
	while ((clock1 = clock()) == clock0) ;
	int j = 0;
	do {
		for (int i = 0; i < 1024; i++) buffy[i] = rng->raw64();
		j++;
	} while ((clock2=clock())-clock1 < duration);

	double delta = (clock2 - clock1) / double(CLOCKS_PER_SEC);//seconds
	double amount = j / 128.0;//megabytes
	double rate = amount / delta;

	//just to make very sure that some smart compiler won't optimize everything away:
	uint64_t a = 0;
	for (int i = 0; i < 1024; i++) a |= buffy[i];
	if (a == 0) std::print("unlikely!");

	return rate;
}
template<typename RNG> double measure_RNG_performance(int duration) {
	RNG rng(PractRand::SEED_AUTO);
	if (RNG::OUTPUT_BITS == 64) return _measure_RNG_performance_64(&rng, duration);
	else return _measure_RNG_performance_32(&rng, duration);
}

#pragma once

#include "PractRand/RNGs/hc256.h"
#include "PractRand/rng_basics.h"
#include "RNG_from_name.h"
#include "parse_number.h"

#include <bit>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <print>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

class Seeder_MetaRNG : public PractRand::RNGs::vRNG64 {
public:
	PractRand::RNGs::Polymorphic::hc256 known_good;
	PractRand::RNGs::vRNG* base_rng;
	uint64_t current_seed{};

	std::set<uint64_t> unordered_history;
	std::deque<uint64_t> history;
	unsigned int history_limit{1024};

	explicit Seeder_MetaRNG(PractRand::RNGs::vRNG* base_rng_) : known_good(PractRand::SEED_NONE), base_rng(base_rng_) {
		//current_seed = known_good.raw64();
		//record_seed(current_seed);
	}
	~Seeder_MetaRNG() override { delete base_rng; }
	Seeder_MetaRNG(const Seeder_MetaRNG&) = delete;
	Seeder_MetaRNG& operator=(const Seeder_MetaRNG&) = delete;
	Seeder_MetaRNG(Seeder_MetaRNG&&) = delete;
	Seeder_MetaRNG& operator=(Seeder_MetaRNG&&) = delete;
	void autoseed() override {
		known_good.autoseed();
		current_seed = known_good.raw64();
		record_seed(current_seed);
	}
	void seed(uint64_t seed_low, uint64_t seed_high) override {
		known_good.seed(seed_low, seed_high);
		current_seed = known_good.raw64();
		record_seed(current_seed);
	}
	using vRNG::seed;
	bool record_seed(uint64_t new_seed) {
		if (!unordered_history.insert(new_seed).second) return false;
		current_seed = new_seed;
		history.push_back(current_seed);
		if (history.size() > history_limit) {
			unordered_history.erase(history.front());
			history.pop_front();
		}
		return true;
	}
	void evolve_seed() {
		uint64_t bits_tried = 0;
		while (true) {
			uint64_t bit = 1ULL << known_good.rand_i32(64);
			uint64_t new_seed = current_seed ^ bit;
			bits_tried |= bit;
			if (record_seed(new_seed)) return;
			if (0 == ~bits_tried) {
				while (true) {
					if (record_seed(known_good.raw64())) return;
				}
			}
		}
	}
	uint64_t raw64() override {
		base_rng->seed(current_seed);
		uint64_t rv = base_rng->raw64();
		evolve_seed();
		return rv;
	}
	[[nodiscard]] std::string get_name() const override {
		std::ostringstream tmp;
		tmp << "SeedingTester(" << base_rng->get_name() << ")";
		return tmp.str();
	}
	void walk_state(PractRand::StateWalkingObject*) override {}
	static PractRand::RNGs::vRNG* _factory(std::vector<std::string>& params) {
		if (params.size() != 1) {params.emplace_back("wrong number of parameters - should be SeedingTester(rng)"); return nullptr; }
		PractRand::RNGs::vRNG* rng = RNG_Factories::create_rng(params[0]);
		if (!rng) return nullptr;
		return new Seeder_MetaRNG(rng);
	}
	static void register_name() {
		RNG_Factories::RNG_factory_index["SeedingTester"] = _factory;
	}
};
class EntropyPool_MetaRNG : public PractRand::RNGs::vRNG64 {
public:
	using Transform = uint64_t;
	PractRand::RNGs::Polymorphic::hc256 known_good;
	PractRand::RNGs::vRNG* base_entropy_pool;
	unsigned int min_length, max_length;
	unsigned int history_length{16384};
	std::vector<uint8_t> current_seed;
	Transform last_transform{};
	std::multiset<uint64_t> unordered_history;//hashes only
	std::deque<std::pair<std::multiset<uint64_t>::iterator, Transform> > history;//hashes first, then transform applied - newest at front

	//what it should be: (but the current version is good enough)
	//std::map<uint64_t,uint64_t> unordered_history;// hashes -> positions;
	//std::deque<std::pair<std::map<uint64_t,uint64_t>::iterator,Transform> > history;//hashes first, then transform applied - newest at front
	//uint64_t position;//starts at 0, incremented after every entropy string

	EntropyPool_MetaRNG(PractRand::RNGs::vRNG* base_entropy_pool_, int min_length_, int max_length_) : known_good(PractRand::SEED_NONE), base_entropy_pool(base_entropy_pool_), min_length(min_length_), max_length(max_length_) {
		//int len = (min_length + max_length) / 2;
		current_seed.reserve(max_length);
		//current_seed.resize(len);
		//for (int i = 0; i < len; i++) current_seed[i] = known_good.raw8();
		//last_transform = ???;
	}
	~EntropyPool_MetaRNG() override { delete base_entropy_pool; }
	EntropyPool_MetaRNG(const EntropyPool_MetaRNG&) = delete;
	EntropyPool_MetaRNG& operator=(const EntropyPool_MetaRNG&) = delete;
	EntropyPool_MetaRNG(EntropyPool_MetaRNG&&) = delete;
	EntropyPool_MetaRNG& operator=(EntropyPool_MetaRNG&&) = delete;
	void autoseed() override {
		known_good.autoseed();
		int len = (min_length + max_length) / 2;
		current_seed.resize(len);
		for (int i = 0; i < len; i++) current_seed[i] = known_good.raw8();
	}
	void seed(uint64_t seed_low, uint64_t seed_high) override {
		known_good.seed(seed_low, seed_high);
		int len = (min_length + max_length) / 2;
		current_seed.resize(len);
		for (int i = 0; i < len; i++) current_seed[i] = known_good.raw8();
	}
	using vRNG::seed;
	Transform pick_random_transform(const std::vector<uint8_t>& message) {
		while (true) {
			if (known_good.rand_float() < 0.96) {//toggle bit
				return known_good.rand_i32(message.size() * 8) + (uint64_t(0) << 56);
			}
			if (known_good.rand_float() < 0.50) {//insertion
				if (message.size() >= max_length) continue;
				//low 8 bits = value to insert ; next 28 bits = position to insert at ; top 8 bits = action type
				uint64_t position = known_good.rand_i32(message.size() + 1);
				return known_good.raw8() + (position << 8) + (uint64_t(1) << 56);
			}
			else {//deletion
				if (message.size() <= min_length) continue;
				uint64_t position = known_good.rand_i32(message.size());
				return message[position] + (position << 8) + (uint64_t(2) << 56);
			}
		}
	}
	static void apply_transform(std::vector<uint8_t>& message, Transform transform) {
		//toggle bit, add byte at end, add byte at beginning, remove byte at end, remove byte at beginning
		//adds or removals must include the data added or removed in addition to the action
		switch (transform >> 56) {
		case 0://toggle bit
			message[transform >> 3] ^= 1 << (transform & 7);
			break;
		case 1://insert byte
		{
				   int position = (transform >> 8) & ((1ULL << 28) - 1);
				   auto value = static_cast<uint8_t>(transform & 255);
				   int old_size = message.size();
				   if (position > old_size) { std::println("internal error - invalid EntropyPool_MetaRNG transform (insert)"); std::exit(1); }
				   message.resize(old_size + 1);
				   if (position < old_size) std::memmove(&message[position + 1], &message[position], old_size - position);
				   message[position] = value;
		}
			break;
		case 2://delete byte
		{
				   int position = (transform >> 8) & ((1ULL << 28) - 1);
				   auto value = static_cast<uint8_t>(transform & 255);
				   int old_size = message.size();
				   if (message[position] != value || position >= old_size) { std::println("internal error - invalid EntropyPool_MetaRNG transform (deletion)"); std::exit(1); }
				   if (position != old_size - 1) std::memmove(&message[position], &message[position + 1], old_size - 1 - position);
				   message.resize(old_size - 1);
		}
			break;
		default:
			std::println("internal error - unrecognized EntropyPool_MetaRNG transform");
			std::exit(1);
		}
	}
	static void apply_inverse_transform(std::vector<uint8_t>& message, Transform transform) {
		switch (transform >> 56) {
		case 0://reverse a toggle bit by doing the same thing
			apply_transform(message, transform);
			break;
		case 1://reverse an insertion with a deletion
			apply_transform(message, transform + (uint64_t(1) << 56));
			break;
		case 2://reverse a deletion with an insertion
			apply_transform(message, transform - (uint64_t(1) << 56));
			break;
		default:
			break;
		}
	}
	[[nodiscard]] uint64_t hash_message(const std::vector<uint8_t>& message) const {
		base_entropy_pool->reset_entropy();
		base_entropy_pool->add_entropy_N(message.data(), message.size());
		//base_entropy_pool->add_entropy64(0);
		base_entropy_pool->flush_buffers();
		return base_entropy_pool->raw64();
	}
	void check_history_length() {
		while (history.size() > history_length) {
			unordered_history.erase(history.back().first);
			history.pop_back();
		}
	}
	static int hamming_distance(const uint8_t* message1, const uint8_t* message2, int n) {
		uint32_t sum = 0;
		for (int i = 0; i < n; i++) sum += std::popcount(static_cast<unsigned int>(message1[i] ^ message2[i]));
		return sum;
	}
	bool check_conflict(const std::vector<uint8_t>& message) {
		std::vector<uint8_t> rewound = current_seed;
		for (auto& entry : history) {
			//if (message.size() == rewound.size() && !std::memcmp(&message[0], &rewound[0], message.size())) {
			if (message.size() == rewound.size() && !hamming_distance(message.data(), rewound.data(), message.size())) {
				return true;
			}
			apply_inverse_transform(rewound, entry.second);
		}
		return false;
	}
	void evolve_seed() {
		while (true) {
			Transform t = pick_random_transform(current_seed);
			std::vector<uint8_t> new_seed = current_seed;
			apply_transform(new_seed, t);
			uint64_t hash = hash_message(new_seed);
			std::pair<std::multiset<uint64_t>::iterator, std::multiset<uint64_t>::iterator> sitr = unordered_history.equal_range(hash);
			if (sitr.first == sitr.second || !check_conflict(new_seed)) {//no conflicts
				current_seed.swap(new_seed);
				std::multiset<uint64_t>::iterator it;
				if (sitr.first == unordered_history.end()) it = unordered_history.insert(hash);
				else it = unordered_history.insert(--sitr.first, hash);
				history.emplace_front(it, t);
				check_history_length();
				return;
			}
		}
	}
	uint64_t raw64() override {
		uint64_t rv = hash_message(current_seed);
		evolve_seed();
		return rv;
	}
	[[nodiscard]] std::string get_name() const override {
		std::ostringstream tmp;
		tmp << "EntropyPoolingTester(" << base_entropy_pool->get_name() << "," << min_length << "to" << max_length << ")";
		return tmp.str();
	}
	void walk_state(PractRand::StateWalkingObject*) override {}
	static PractRand::RNGs::vRNG* _factory(std::vector<std::string>& params) {
		if (params.size() != 3) { params.emplace_back("wrong number of parameters - should be EntropyPoolingTester(rng,minlength,maxlength)"); return nullptr; }
		int minlength = 0;
		int maxlength = 0;
		if (!parse_number(params[1], minlength) || !parse_number(params[2], maxlength)) { params.emplace_back("EntropyPoolingTester parameters must be integers"); return nullptr; }
		if (minlength < 1 || maxlength < 1 || minlength > maxlength || maxlength > 500) { params.emplace_back("EntropyPoolingTester parameters out of range - 0 < minlength <= maxlength < 500"); return nullptr; }
		PractRand::RNGs::vRNG* rng = RNG_Factories::create_rng(params[0]);
		if (!rng) return nullptr;
		return new EntropyPool_MetaRNG(rng, minlength, maxlength);
	}
	static void register_name() {
		RNG_Factories::RNG_factory_index["EntropyPoolingTester"] = _factory;
	}
};

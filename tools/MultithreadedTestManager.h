#pragma once

#include "PractRand/Tests/transforms.h"
#include "TestManager.h"

#include <array>
#include <condition_variable>
#include <mutex>
#include <stop_token>
#include <thread>

// Runs each test on its own thread.  The calling thread fills a ring of chunks, and every test
// works through them in order at its own pace.  A chunk is refilled once every test has finished
// it, so a test that stalls holds up the others only if the ring runs out.
class MultithreadedTestManager : public TestManager {
	struct Chunk {
		std::vector<PractRand::Tests::TestBlock> blocks; // allocated when the chunk is first filled
		int prefix_blocks{};
		int main_blocks{};
		int tests_pending{}; // how many tests haven't finished this chunk
	};
	static constexpr int NUM_CHUNKS = 8;
	std::array<Chunk, NUM_CHUNKS> chunks;
	int64_t chunks_published{}; // written only by the calling thread
	std::mutex mutex; // guards chunks_published and every tests_pending
	std::condition_variable_any chunk_published;
	std::condition_variable chunk_finished;
	// Declared last, so the threads join before anything they use is destroyed.
	std::vector<std::jthread> threads;

	static void run_test(PractRand::Tests::TestBaseclass* test, PractRand::Tests::TestBlock* base_block, uint64_t numblocks) {
		constexpr int MAX_BLOCKS_PER_CALL = 1ULL << 18;
		while (numblocks > MAX_BLOCKS_PER_CALL) {
			test->test_blocks(base_block,MAX_BLOCKS_PER_CALL);
			numblocks -= MAX_BLOCKS_PER_CALL;
			base_block += MAX_BLOCKS_PER_CALL;
		}
		if (numblocks) test->test_blocks(base_block,static_cast<int>(numblocks));
	}
	void run_thread(const std::stop_token& stop, PractRand::Tests::TestBaseclass* test) {
		for (int64_t i = 0; ; i++) {
			{
				std::unique_lock lock(mutex);
				// After a stop request, this is false only once every published chunk is tested.
				if (!chunk_published.wait(lock, stop, [this, i] { return chunks_published > i; })) return;
			}
			Chunk& chunk = chunks[i % NUM_CHUNKS];
			run_test(test, &chunk.blocks[chunk.prefix_blocks], chunk.main_blocks);
			bool finished = false;
			{
				const std::scoped_lock lock(mutex);
				chunk.tests_pending--;
				finished = !chunk.tests_pending;
			}
			if (finished) chunk_finished.notify_one();
		}
	}
	void fill_chunk(Chunk& chunk, uint64_t num_blocks) {
		int new_prefix_blocks = blocks_to_repeat;
		if (new_prefix_blocks > prefix_blocks + main_blocks)
			new_prefix_blocks = prefix_blocks + main_blocks;
		chunk.blocks.resize(max_buffer_amount + blocks_to_repeat);
		if (new_prefix_blocks) {
			// Tests may still be reading the previous chunk, but nothing writes to it until the
			// ring comes back around.
			const Chunk& previous = chunks[(chunks_published + NUM_CHUNKS - 1) % NUM_CHUNKS];
			std::memcpy(
				chunk.blocks.data(),
				&previous.blocks[prefix_blocks + main_blocks - new_prefix_blocks],
				PractRand::Tests::TestBlock::SIZE * new_prefix_blocks
			);
		}
		prefix_blocks = new_prefix_blocks;
		main_blocks = (num_blocks > max_buffer_amount) ? max_buffer_amount : uint32_t(num_blocks);
		chunk.blocks[prefix_blocks].fill(rng, main_blocks);
		chunk.prefix_blocks = prefix_blocks;
		chunk.main_blocks = main_blocks;
		blocks_so_far += main_blocks;
	}
	void wait_for_chunk(const Chunk& chunk) {
		std::unique_lock lock(mutex);
		chunk_finished.wait(lock, [&chunk] { return !chunk.tests_pending; });
	}


public:
	MultithreadedTestManager(PractRand::Tests::ListOfTests* tests_, PractRand::RNGs::vRNG* known_good_, int max_buffer_amount_ = 1 << (27-10)) : TestManager(tests_, known_good_, max_buffer_amount_) {
		//for (auto& test : tests->tests) test->init(known_good);//TestManager() does this
		for (auto* test : tests->tests) {
			auto* fold = dynamic_cast<PractRand::Tests::Transforms::multiplex*>(test);
			if (fold) fold->set_parallel_subtests(true);
		}
		for (auto* test : tests->tests) {
			threads.emplace_back([this, test](const std::stop_token& stop) { run_thread(stop, test); });
		}
	}
	// Returns once every block is passed to the threads, which may be before they are tested.
	void test(uint64_t num_blocks) override {
		while (num_blocks) {
			Chunk& chunk = chunks[chunks_published % NUM_CHUNKS];
			wait_for_chunk(chunk);
			fill_chunk(chunk, num_blocks);
			num_blocks -= main_blocks;
			{
				const std::scoped_lock lock(mutex);
				chunk.tests_pending = static_cast<int>(threads.size());
				chunks_published++;
			}
			chunk_published.notify_all();
		}
	}
	void finish_testing() override {
		for (const auto& chunk : chunks) wait_for_chunk(chunk);
	}
	void reset(PractRand::RNGs::vRNG* rng_) override {//resets contents for starting a new test run ; if rng is NULL then it will reuse the current RNG
		finish_testing();
		TestManager::reset(rng_);
		// The next chunk takes over the buffer that TestManager::reset() allocated.
		chunks[chunks_published % NUM_CHUNKS].blocks.swap(buffer);
		if (!rng) PractRand::issue_error();
	}
};

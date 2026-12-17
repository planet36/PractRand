#pragma once

//the interface:

#define THREADFUNC_CALLING_CONVENTION
#define THREADFUNC_RETURN_TYPE void *
namespace Threading {
	void create_thread( THREADFUNC_RETURN_TYPE (THREADFUNC_CALLING_CONVENTION *threadfunc)(void*), void* param );
	void sleep(int milliseconds);
	class Lock {
		//implementation details hidden (by ugly methods)
		//in order to avoid platform-specific include files here
		//make sure this is large enough to hold whatever the real implementation is
		static constexpr int MAX_IMPL_SIZE = 64;
		union {
			char impl_data[MAX_IMPL_SIZE];
			long long aligned_data;//to force a reasonable alignment
		};
	public:
		Lock();
		~Lock();
		void enter();
		void leave();
		bool try_enter();//true on success
		void _assert_is_held();//throw exception if lock is not held by current thread
#if defined _DEBUG
		void assert_is_held() {_assert_is_held();}
#else
		void assert_is_held() {}
#endif
	};
}


//the implementation details:

#include "PractRand/rng_basics.h"

#include <unistd.h>
#include <pthread.h>
#include <time.h>

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <print>
namespace Threading {
	//compile time assert that Lock is big enough:
	static_assert(sizeof(Lock) >= sizeof(pthread_mutex_t));
	static void _issue_pthread_error(int number, const char* msg) {
		std::print(stderr, "errno = {}: {}", number, std::strerror(number));
		PractRand::issue_error(msg);
	}
	void sleep(int milliseconds) {
		struct timespec ts;
		ts.tv_sec = 0;
		if (milliseconds > 1000) {
			ts.tv_sec = milliseconds / 1000;
			milliseconds -= ts.tv_sec * 1000;
		}
		ts.tv_nsec = milliseconds * 1000 + 1;
		nanosleep(&ts, NULL);
	}
	void create_thread( THREADFUNC_RETURN_TYPE (THREADFUNC_CALLING_CONVENTION *func)(void*), void* param ) {
		pthread_t thread;
		if (pthread_create(&thread, NULL, func, param)) {
			_issue_pthread_error(errno, "Threading::create_thread: pthread_create failed");

		}
		if (pthread_detach(thread)) {
			_issue_pthread_error(errno, "Threading::create_thread: pthread_create failed");
		}
	}
	Lock::Lock() {
		//InitializeCriticalSectionAndSpinCount((CRITICAL_SECTION*)&impl_data, 2000);
		if (pthread_mutex_init( (pthread_mutex_t* )&impl_data, NULL )) {
			_issue_pthread_error(errno, "Lock constructor: pthread_mutex_init failed");
		}
	}
	Lock::~Lock() {
		//DeleteCriticalSection((CRITICAL_SECTION*)&impl_data);
		if (pthread_mutex_destroy( (pthread_mutex_t* )&impl_data )) {
			_issue_pthread_error(errno, "Lock destructor: pthread_mutex_destroy failed");
		}
	}
	void Lock::enter() {
		//EnterCriticalSection((CRITICAL_SECTION*)&impl_data);
		if (pthread_mutex_lock( (pthread_mutex_t* )&impl_data )) {
			_issue_pthread_error(errno, "Lock::enter: pthread_mutex_lock failed");
		}
	}
	void Lock::leave() {
		//LeaveCriticalSection((CRITICAL_SECTION*)&impl_data);
		if (pthread_mutex_unlock( (pthread_mutex_t* )&impl_data )) {
			_issue_pthread_error(errno, "Lock::leave: pthread_mutex_unlock failed");
		}
	}
	bool Lock::try_enter() {
		//return TryEnterCriticalSection((CRITICAL_SECTION*)&impl_data) ? true : false;
		return pthread_mutex_trylock( (pthread_mutex_t* )&impl_data ) ? false : true;
	}
	//how to implement this in pthreads?
	/*void Lock::_assert_is_held() {
#ifdef _DEBUG
		CRITICAL_SECTION * cs = (CRITICAL_SECTION*)&impl_data;
		if (DWORD(cs->OwningThread) != GetCurrentThreadId()) {
			std::fprintf(stderr, "lock not held");
			std::exit(1);
		}
#endif
	}*/
}

#pragma once
#include <sys/mman.h>
#include <new>
#include <cstddef>

// Large, zero-initialized workspace for hash tables. The kernel can
// coalesce pages to reduce translation misses on scattered accesses.
template<typename T> struct Buffer {
    size_t capacity=0;
    T *ptr=nullptr;
    Buffer()=default;
    Buffer(const Buffer&)=delete;
    ~Buffer(){reset();}
    void reset(size_t n=0) {
        if(ptr) munmap(ptr,capacity*sizeof(T));
        ptr=nullptr;
        capacity=0;
        if(n) {
            void* p=mmap(nullptr,n*sizeof(T),PROT_READ|PROT_WRITE,MAP_ANONYMOUS|MAP_PRIVATE,-1,0);
            if(p==MAP_FAILED) throw std::bad_alloc();
            madvise(p,n*sizeof(T),MADV_HUGEPAGE);
            ptr=static_cast<T*>(p);
            capacity=n;
        }
    }
    T& operator[](size_t n) const {return ptr[n];}
};

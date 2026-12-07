#pragma once
// STL reading (ASCII + binary) and streamed binary STL writing.

#include <cstdint>
#include <cstdio>
#include <string>

#include "latticer/mesh.hpp"

namespace lat {

// Reads ASCII or binary STL (auto-detected). Throws std::runtime_error on failure.
TriangleSoup readStl(const std::string& path);
// Reads and welds into an indexed mesh.
TriMesh loadStl(const std::string& path);

void writeStl(const std::string& path, const TriMesh& mesh);
void writeStl(const std::string& path, const TriangleSoup& soup);

// Streams triangles straight to disk; the triangle count in the header is patched on close().
// Memory use is constant regardless of how many triangles are written.
class StlStreamWriter {
public:
    StlStreamWriter() = default;
    ~StlStreamWriter();
    StlStreamWriter(const StlStreamWriter&) = delete;
    StlStreamWriter& operator=(const StlStreamWriter&) = delete;

    void open(const std::string& path);
    void write(const Triangle* tris, size_t count);
    void close();
    uint64_t count() const { return count_; }

private:
    std::FILE* file_ = nullptr;
    uint64_t count_ = 0;
};

}  // namespace lat

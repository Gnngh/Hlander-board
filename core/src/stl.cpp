#include "latticer/stl.hpp"

#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace lat {

namespace {

bool looksBinary(const std::vector<char>& data) {
    if (data.size() < 84) return false;
    uint32_t n;
    std::memcpy(&n, data.data() + 80, 4);
    // A binary STL's size is exactly determined by its triangle count. This also covers
    // binary files whose 80-byte header happens to begin with "solid".
    if (uint64_t(84) + uint64_t(n) * 50 == data.size()) return true;
    return std::strncmp(data.data(), "solid", 5) != 0;
}

TriangleSoup parseBinary(const std::vector<char>& data) {
    uint32_t n;
    std::memcpy(&n, data.data() + 80, 4);
    if (uint64_t(84) + uint64_t(n) * 50 > data.size())
        throw std::runtime_error("STL: binary file is truncated");
    TriangleSoup soup(n);
    const char* p = data.data() + 84;
    for (uint32_t i = 0; i < n; ++i, p += 50) {
        float f[12];
        std::memcpy(f, p, 48);
        for (int k = 0; k < 3; ++k) soup[i].v[k] = {f[3 + 3 * k], f[4 + 3 * k], f[5 + 3 * k]};
    }
    return soup;
}

TriangleSoup parseAscii(const std::vector<char>& data) {
    std::istringstream in(std::string(data.begin(), data.end()));
    TriangleSoup soup;
    std::string tok;
    Triangle cur;
    int k = 0;
    while (in >> tok) {
        if (tok == "vertex") {
            Vec3 v;
            if (!(in >> v.x >> v.y >> v.z)) throw std::runtime_error("STL: bad ASCII vertex");
            if (k < 3) cur.v[k] = v;
            ++k;
        } else if (tok == "endfacet") {
            if (k != 3) throw std::runtime_error("STL: ASCII facet without 3 vertices");
            soup.push_back(cur);
            k = 0;
        }
    }
    return soup;
}

void putTriangle(char* out, const Triangle& t) {
    Vec3 n = t.normal();
    float f[12] = {n.x, n.y, n.z};
    for (int k = 0; k < 3; ++k) {
        f[3 + 3 * k] = t.v[k].x;
        f[4 + 3 * k] = t.v[k].y;
        f[5 + 3 * k] = t.v[k].z;
    }
    std::memcpy(out, f, 48);
    out[48] = out[49] = 0;
}

}  // namespace

TriangleSoup readStl(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("STL: cannot open " + path);
    std::vector<char> data((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    TriangleSoup soup = looksBinary(data) ? parseBinary(data) : parseAscii(data);
    if (soup.empty()) throw std::runtime_error("STL: no triangles in " + path);
    return soup;
}

TriMesh loadStl(const std::string& path) { return weld(readStl(path)); }

void writeStl(const std::string& path, const TriangleSoup& soup) {
    StlStreamWriter w;
    w.open(path);
    w.write(soup.data(), soup.size());
    w.close();
}

void writeStl(const std::string& path, const TriMesh& mesh) {
    TriangleSoup soup(mesh.triCount());
    for (size_t i = 0; i < mesh.triCount(); ++i) soup[i] = mesh.triangle(i);
    writeStl(path, soup);
}

StlStreamWriter::~StlStreamWriter() {
    if (file_) std::fclose(file_);
}

void StlStreamWriter::open(const std::string& path) {
    file_ = std::fopen(path.c_str(), "wb");
    if (!file_) throw std::runtime_error("STL: cannot write " + path);
    char header[84] = {};
    std::snprintf(header, 80, "binary STL written by latticer");
    std::fwrite(header, 1, 84, file_);
    count_ = 0;
}

void StlStreamWriter::write(const Triangle* tris, size_t count) {
    if (!file_) throw std::runtime_error("STL: writer not open");
    std::vector<char> buf(count * 50);
    for (size_t i = 0; i < count; ++i) putTriangle(buf.data() + 50 * i, tris[i]);
    if (std::fwrite(buf.data(), 1, buf.size(), file_) != buf.size())
        throw std::runtime_error("STL: write failed (disk full?)");
    count_ += count;
}

void StlStreamWriter::close() {
    if (!file_) return;
    if (count_ > 0xFFFFFFFFull) {
        std::fclose(file_);
        file_ = nullptr;
        throw std::runtime_error("STL: more than 4.29 billion triangles; binary STL cannot hold this");
    }
    uint32_t n = uint32_t(count_);
    std::fseek(file_, 80, SEEK_SET);
    std::fwrite(&n, 4, 1, file_);
    std::fclose(file_);
    file_ = nullptr;
}

}  // namespace lat

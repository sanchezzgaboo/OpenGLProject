#ifndef COMPRESS_H
#define COMPRESS_H

#include <cstdint>
#include <string>
#include <vector>

// The packing that PDF and PNG use: zlib, RFC 1950 and 1951. A piece that was already written becomes a distance and a length
// (LZ77, J. Ziv and A. Lempel, 1977), and the most common codes are the shortest ones (D. A. Huffman, 1952)
std::string deflated(const std::string& data);

// The file of an image in the format PNG. pixels: rows from the top, with 3 or 4 bytes for each point
std::string pngFile(const std::vector<unsigned char>& pixels, int width, int height, int channels, double dpi = 0);

#endif // COMPRESS_H

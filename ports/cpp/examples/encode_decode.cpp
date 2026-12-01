// Comb Code C++ example: encode a text payload to a PNG, decode it back.
#include <iostream>
#include <string>
#include <vector>
#include "../prism.hpp"

int main() {
    try {
        const std::string text = "Hello from Comb Code";

        // Encode: automatic size, 20% repair data, color mode, 12 px per cell unit.
        prism::encodePng(std::vector<uint8_t>(text.begin(), text.end()),
                         "hello.png", -1, 1, prism::MODE_COLOR,
                         prism::TYPE_TEXT, 12);
        std::cout << "encoded " << text.size() << " bytes -> hello.png\n";

        // Decode it back.
        prism::DecodeResult r = prism::decodePng("hello.png");
        std::string out(r.bytes.begin(), r.bytes.end());
        std::cout << "decoded " << r.bytes.size() << " bytes: " << out << "\n";

        bool ok = out == text;
        std::cout << "round-trip " << (ok ? "OK" : "MISMATCH") << "\n";
        return ok ? 0 : 1;
    } catch (const prism::Error &e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}

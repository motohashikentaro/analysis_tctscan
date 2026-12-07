#include <fstream>
#include <iostream>
#include <cstdint>
#include <iomanip>

int main(int argc, char* argv[]){
    std::ifstream file("sample_data/C1--scan--00000.trc", std::ios::binary);

    long long n = std::stoll(argv[1]);
    long long m = std::stoll(argv[2]);

    file.seekg(n, std::ios::beg);

    for(long long i=n; i<m; i++){
        std::uint8_t byte;
        file.read(reinterpret_cast<char*>(&byte), 1);
        
        char ascii;

        ascii = (byte >= 0x20 && byte <= 0x7E)
            ? static_cast<char>(byte) : '.';

        std::cout << i << ": "
                  << std::hex << std::setw(2) << std::setfill('0') << static_cast<int>(byte) << " "
                  << std::dec << static_cast<int>(byte) << " "
                  << ascii << std::endl;
    }

}
CSCI 377 Final Project: Huffman Coding vs. Fixed-Length Encoding
Team: Jaylette Jones, Justin Alejo
Language: C++ (C++11 or later)

FILES
  huffman.cpp    Source code (Huffman encoder/decoder, fixed-length baseline,
                 tests, timing)
  small.txt      English text, about 10,000 characters
  medium.txt     English text, about 100,000 characters
  large.txt      English text, about 1,000,000 characters

BUILD
  g++ -O2 -std=c++17 -o huffman huffman.cpp

RUN
  ./huffman
      Interactive mode. Enter a file name (e.g. small.txt) to see its size
      before and after compression, encode/decode times, and whether the
      decoded text matches the original. Enter q to print the running-time
      and compression summary tables. Text files must be in the same folder.

  ./huffman test             Run the correctness tests
  ./huffman demo "<text>"    Show the frequency table, merges, and codes
  ./huffman encode <in> <out>
  ./huffman decode <in> <out>

OUTPUT FILES
  For each file entered, the program writes <name>.huf (compressed) and
  <name>_decoded.txt (decoded from the .huf file).
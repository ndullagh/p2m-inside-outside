Build and run instructions (tested on WSL):

1. Extract the project ZIP and open a terminal in the project directory
   containing CMakeLists.txt.

2. Create the build directory and compile with Release build type:

   mkdir -p build
   cd build
   cmake -DCMAKE_BUILD_TYPE=Release ..
   make -j2

3. From that same build directory, run:

   ./p2m_smoke

Outputs should include benchmark and correctness result CSVs along
with printed output showing an example run on a 192-face cube.
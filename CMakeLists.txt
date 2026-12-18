cmake_minimum_required(VERSION 3.20)
project(P2MSmokeTest LANGUAGES CXX)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(TBB REQUIRED)

add_executable(p2m_smoke
    main.cpp
    KDTree.cpp
    Model.cpp
    RTree.cpp
    VoronoiTetgen.cpp
    tetgen.cpp
)

target_compile_definitions(p2m_smoke PRIVATE LINUX)
target_compile_features(p2m_smoke PRIVATE cxx_std_14)
target_link_libraries(p2m_smoke PRIVATE Eigen3::Eigen TBB::tbb)
cmake_minimum_required(VERSION 3.10)
project(QP_Spline_Path_Optimizer)

set(CMAKE_CXX_STANDARD 14)

# 查找依赖
find_package(osqp REQUIRED)
find_package(Eigen3 REQUIRED)

# 包含目录
include_directories(include)
include_directories(${EIGEN3_INCLUDE_DIRS})

# 添加编译定义（如果需要）
add_definitions(-DOSQP_USE_LONG)

# 可执行文件
add_executable(path_optimizer 
    src/SplineSegment.cpp
    src/QPSolver.cpp 
    src/PathOptimizer.cpp
    src/main.cpp
)

add_executable(path_optimizer_xy 
    src/SplineSegment.cpp
    src/QPSolver.cpp 
    src/PathOptimizerXY.cpp
    src/main_xy.cpp
)

target_link_libraries(path_optimizer_xy osqp::osqp)

# 链接库
target_link_libraries(path_optimizer osqp::osqp)

# 设置C++标准属性
set_target_properties(path_optimizer PROPERTIES
    CXX_STANDARD 14
    CXX_STANDARD_REQUIRED ON
)
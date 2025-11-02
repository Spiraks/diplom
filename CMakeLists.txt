cmake_minimum_required(VERSION 3.10)
project(FDTD)

# Установка стандарта C++
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Включение каталогов с заголовочными файлами
include_directories(${CMAKE_SOURCE_DIR}/src)

# Или лучше использовать target_include_directories (предпочтительный способ)
# add_executable(FDTD_3D ...)
# target_include_directories(FDTD_3D PRIVATE ${CMAKE_SOURCE_DIR}/src)

# Список исходных файлов
set(SOURCES
    src/3D.cpp
    src/FDTD.cpp
    src/Mur.cpp
    src/PML_H.cpp
    src/PML_E.cpp
    src/PML.cpp
)

# Создание исполняемого файла
add_executable(FDTD_3D ${SOURCES})

# Современный способ указания каталогов с заголовками
target_include_directories(FDTD_3D PRIVATE ${CMAKE_SOURCE_DIR}/src)

# Оптимизация для Release сборки
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(FDTD_3D PRIVATE /O2 /Ob2)
else()
    target_compile_options(FDTD_3D PRIVATE /Od /Zi)
endif()

# Дополнительные настройки для Windows
if(WIN32)
    target_compile_options(FDTD_3D PRIVATE /W4)  # Уровень предупреждений
    target_compile_definitions(FDTD_3D PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
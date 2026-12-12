# halo_gui: standalone native research app on the validated C++ core (no physics is re-implemented here).
include(FetchContent)
FetchContent_Declare(imgui  GIT_REPOSITORY https://github.com/ocornut/imgui.git  GIT_TAG v1.91.5 GIT_SHALLOW TRUE)
FetchContent_Declare(implot GIT_REPOSITORY https://github.com/epezent/implot.git GIT_TAG v0.16    GIT_SHALLOW TRUE)
FetchContent_Declare(glfw   GIT_REPOSITORY https://github.com/glfw/glfw.git      GIT_TAG 3.4     GIT_SHALLOW TRUE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(imgui implot glfw)

add_library(imgui_lib STATIC
  ${imgui_SOURCE_DIR}/imgui.cpp ${imgui_SOURCE_DIR}/imgui_draw.cpp ${imgui_SOURCE_DIR}/imgui_tables.cpp
  ${imgui_SOURCE_DIR}/imgui_widgets.cpp ${imgui_SOURCE_DIR}/imgui_demo.cpp
  ${imgui_SOURCE_DIR}/backends/imgui_impl_glfw.cpp ${imgui_SOURCE_DIR}/backends/imgui_impl_opengl3.cpp
  ${implot_SOURCE_DIR}/implot.cpp ${implot_SOURCE_DIR}/implot_items.cpp ${implot_SOURCE_DIR}/implot_demo.cpp)
target_include_directories(imgui_lib SYSTEM PUBLIC ${imgui_SOURCE_DIR} ${imgui_SOURCE_DIR}/backends ${implot_SOURCE_DIR})
target_link_libraries(imgui_lib PUBLIC glfw)
if(WIN32)
  target_link_libraries(imgui_lib PUBLIC opengl32)
else()
  find_package(OpenGL REQUIRED)
  target_link_libraries(imgui_lib PUBLIC OpenGL::GL)
endif()

add_executable(halo_gui halo_gui.cpp)
target_link_libraries(halo_gui PRIVATE halo imgui_lib)
target_compile_definitions(halo_gui PRIVATE HALO_GIT_HASH="${HALO_GIT_HASH}")
if(OpenMP_CXX_FOUND)
  target_link_libraries(halo_gui PRIVATE OpenMP::OpenMP_CXX)
endif()
if(MSVC)
  # a GUI exe, but keep main() so console output stays available when launched from a terminal
  target_link_options(halo_gui PRIVATE /SUBSYSTEM:WINDOWS /ENTRY:mainCRTStartup)
endif()
install(TARGETS halo_gui RUNTIME DESTINATION bin)

add_library(online INTERFACE)


target_include_directories(online
INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}/..
  /usr/local/include/SEAL-4.1/
)


target_link_libraries(online
INTERFACE
  emp-zk
)


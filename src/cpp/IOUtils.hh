#ifndef __IOUTILS_HH__
#define __IOUTILS_HH__

#include <string>
#include <iostream>
#include <sys/stat.h>
#include <sys/types.h>
#include <errno.h>
#include <cstring>

/// Utility functions for file I/O operations
namespace IOUtils {

  /// Create directory if it doesn't exist (including parent directories)
  /// Similar to 'mkdir -p' command
  /// \param path  the directory path to create
  /// \return true if directory exists or was successfully created, false otherwise
  inline bool create_directory(const std::string &path) {
    // Check if directory already exists
    struct stat st;
    if (stat(path.c_str(), &st) == 0) {
      if (S_ISDIR(st.st_mode)) {
        return true;  // Directory already exists
      } else {
        std::cerr << "Error: " << path << " exists but is not a directory" << std::endl;
        return false;
      }
    }
    
    // Try to create the directory
    if (mkdir(path.c_str(), 0755) == 0) {
      return true;  // Successfully created
    }
    
    // If failed due to missing parent, try to create parent first
    if (errno == ENOENT) {
      size_t pos = path.find_last_of('/');
      if (pos != std::string::npos) {
        std::string parent = path.substr(0, pos);
        if (create_directory(parent)) {
          // Parent created, try again
          return mkdir(path.c_str(), 0755) == 0;
        }
      }
    }
    
    std::cerr << "Error: Failed to create directory " << path 
              << ": " << strerror(errno) << std::endl;
    return false;
  }

  /// Check if a path exists
  /// \param path  the path to check
  /// \return true if path exists (file or directory)
  inline bool path_exists(const std::string &path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0;
  }

  /// Check if a path is a directory
  /// \param path  the path to check
  /// \return true if path exists and is a directory
  inline bool is_directory(const std::string &path) {
    struct stat st;
    if (stat(path.c_str(), &st) == 0) {
      return S_ISDIR(st.st_mode);
    }
    return false;
  }

  /// Check if a path is a regular file
  /// \param path  the path to check
  /// \return true if path exists and is a regular file
  inline bool is_file(const std::string &path) {
    struct stat st;
    if (stat(path.c_str(), &st) == 0) {
      return S_ISREG(st.st_mode);
    }
    return false;
  }

  /// Remove trailing slash from path if present
  /// \param path  the path to process
  /// \return path without trailing slash
  inline std::string remove_trailing_slash(const std::string &path) {
    if (!path.empty() && path[path.length()-1] == '/') {
      return path.substr(0, path.length()-1);
    }
    return path;
  }

  /// Join two path components
  /// \param path1  first path component
  /// \param path2  second path component
  /// \return joined path with single '/' separator
  inline std::string join_paths(const std::string &path1, const std::string &path2) {
    std::string p1 = remove_trailing_slash(path1);
    if (p1.empty()) return path2;
    if (path2.empty()) return p1;
    if (path2[0] == '/') return p1 + path2;
    return p1 + "/" + path2;
  }

} // namespace IOUtils

#endif // __IOUTILS_HH__
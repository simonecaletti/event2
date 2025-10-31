#ifndef __CLIUTILS_HH__
#define __CLIUTILS_HH__

#include <string>
#include <iostream>
#include <map>
#include <vector>
#include <sstream>

/// Utility classes for command-line interface parsing
namespace CLIUtils {

  /// Simple command-line argument parser
  class ArgumentParser {
  public:
    /// Constructor
    /// \param prog_name  name of the program (usually argv[0])
    /// \param description  brief description of what the program does
    ArgumentParser(const std::string &prog_name, const std::string &description = "")
      : _prog_name(prog_name), _description(description) {}

    /// Add an integer option
    /// \param flag       command-line flag (e.g., "-nev")
    /// \param var        reference to variable to store the value
    /// \param help_text  help text for this option
    /// \param default_val default value
    void add_option(const std::string &flag, int &var, const std::string &help_text, int default_val) {
      var = default_val;
      _int_options[flag] = &var;
      _help_texts[flag] = help_text;
      _defaults[flag] = std::to_string(default_val);
    }

    /// Add a double option
    /// \param flag       command-line flag (e.g., "-sqrts")
    /// \param var        reference to variable to store the value
    /// \param help_text  help text for this option
    /// \param default_val default value
    void add_option(const std::string &flag, double &var, const std::string &help_text, double default_val) {
      var = default_val;
      _double_options[flag] = &var;
      _help_texts[flag] = help_text;
      std::ostringstream oss;
      oss << default_val;
      _defaults[flag] = oss.str();
    }

    /// Add a string option
    /// \param flag       command-line flag (e.g., "-out")
    /// \param var        reference to variable to store the value
    /// \param help_text  help text for this option
    /// \param default_val default value
    void add_option(const std::string &flag, std::string &var, const std::string &help_text, 
                    const std::string &default_val = "") {
      var = default_val;
      _string_options[flag] = &var;
      _help_texts[flag] = help_text;
      _defaults[flag] = default_val;
    }

    /// Parse command-line arguments
    /// \param argc  argument count
    /// \param argv  argument values
    /// \return true if parsing succeeded, false if help was requested or error occurred
    bool parse(int argc, char** argv) {
      for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        
        // Check for help flag
        if (arg == "-h" || arg == "--help") {
          print_help();
          return false;
        }

        // Check if we have a value for this flag
        if (i + 1 >= argc) {
          std::cerr << "Error: Flag " << arg << " requires a value" << std::endl;
          return false;
        }

        // Try to match and parse the option
        bool matched = false;

        // Check integer options
        if (_int_options.find(arg) != _int_options.end()) {
          *_int_options[arg] = atoi(argv[++i]);
          matched = true;
        }
        // Check double options
        else if (_double_options.find(arg) != _double_options.end()) {
          *_double_options[arg] = atof(argv[++i]);
          matched = true;
        }
        // Check string options
        else if (_string_options.find(arg) != _string_options.end()) {
          *_string_options[arg] = argv[++i];
          matched = true;
        }

        if (!matched) {
          std::cerr << "Error: Unknown option " << arg << std::endl;
          std::cerr << "Use -h or --help for usage information" << std::endl;
          return false;
        }
      }
      return true;
    }

    /// Print help message
    void print_help() const {
      std::cout << "Usage: " << _prog_name << " [options]" << std::endl;
      if (!_description.empty()) {
        std::cout << std::endl << _description << std::endl;
      }
      std::cout << std::endl << "Options:" << std::endl;

      // Collect all flags for sorted output
      std::vector<std::string> all_flags;
      for (auto const& opt : _int_options) all_flags.push_back(opt.first);
      for (auto const& opt : _double_options) all_flags.push_back(opt.first);
      for (auto const& opt : _string_options) all_flags.push_back(opt.first);
      
      // Print options with their help text
      for (const auto& flag : all_flags) {
        auto it = _help_texts.find(flag);
        auto dit = _defaults.find(flag);
        if (it != _help_texts.end()) {
          std::cout << "  " << flag << " <value>  " << it->second;
          if (dit != _defaults.end() && !dit->second.empty()) {
            std::cout << " (default: " << dit->second << ")";
          }
          std::cout << std::endl;
        }
      }
      std::cout << "  -h, --help      Show this help message" << std::endl;
    }

    /// Print configuration summary
    void print_config(const std::string &title = "Configuration") const {
      std::cout << "========================================" << std::endl;
      std::cout << title << std::endl;
      std::cout << "========================================" << std::endl;

      // Print all options with their current values
      for (const auto& opt : _int_options) {
        std::cout << opt.first << " = " << *opt.second << std::endl;
      }
      for (const auto& opt : _double_options) {
        std::cout << opt.first << " = " << *opt.second << std::endl;
      }
      for (const auto& opt : _string_options) {
        std::cout << opt.first << " = " << *opt.second << std::endl;
      }
      std::cout << "========================================" << std::endl;
    }

  private:
    std::string _prog_name;
    std::string _description;
    std::map<std::string, int*> _int_options;
    std::map<std::string, double*> _double_options;
    std::map<std::string, std::string*> _string_options;
    std::map<std::string, std::string> _help_texts;
    std::map<std::string, std::string> _defaults;
  };

} // namespace CLIUtils

#endif // __CLIUTILS_HH__
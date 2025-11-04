// merge_parallel_results.cc
//
// Utility to merge results from parallel EVENT2 runs
//
// This program reads binary state files from multiple parallel jobs and
// merges them into a single combined result with proper statistical treatment.
//
// Usage:
//   merge_parallel_results <output_dir> <output_file_prefix>
//
// Example:
//   merge_parallel_results parallel_run_001 thetag_LO
//
// This will:
//   1. Find all job_XXXX/thetag_LO.dat.state files in parallel_run_001/
//   2. Load and merge the binary state files
//   3. Write merged result to parallel_run_001/merged_thetag_LO.dat
//
// Author: Simone Caletti
// Date: November 2025

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <sys/stat.h>
#include <dirent.h>
#include "SimpleHist.hh"
#include "AverageAndError.hh"

using namespace std;

// Check if a file exists
bool file_exists(const string& filename) {
    struct stat buffer;
    return (stat(filename.c_str(), &buffer) == 0);
}

// Check if a directory exists
bool directory_exists(const string& dirname) {
    struct stat buffer;
    return (stat(dirname.c_str(), &buffer) == 0 && S_ISDIR(buffer.st_mode));
}

// Find all job directories in output directory
vector<string> find_job_directories(const string& output_dir) {
    vector<string> job_dirs;
    
    DIR* dir = opendir(output_dir.c_str());
    if (dir == nullptr) {
        cerr << "Error: Cannot open directory " << output_dir << endl;
        return job_dirs;
    }
    
    struct dirent* entry;
    while ((entry = readdir(dir)) != nullptr) {
        string name = entry->d_name;
        // Look for directories matching job_XXXX pattern
        if (name.find("job_") == 0 && name.length() >= 8) {
            string full_path = output_dir + "/" + name;
            if (directory_exists(full_path)) {
                job_dirs.push_back(full_path);
            }
        }
    }
    closedir(dir);
    
    // Sort directories by name for consistent ordering
    sort(job_dirs.begin(), job_dirs.end());
    
    return job_dirs;
}

// Merge SimpleHist objects from multiple state files
bool merge_histograms(const vector<string>& state_files, SimpleHist& merged_hist) {
    if (state_files.empty()) {
        cerr << "Error: No state files to merge" << endl;
        return false;
    }
    
    // Load first histogram to initialize merged_hist
    ifstream first_file(state_files[0], ios::binary);
    if (!first_file) {
        cerr << "Error: Cannot open " << state_files[0] << endl;
        return false;
    }
    merged_hist.deserialize(first_file);
    first_file.close();
    
    cout << "Initialized merge with: " << state_files[0] << endl;
    cout << "  Histogram has " << merged_hist.n_bins() << " bins" << endl;
    cout << "  Range: [" << merged_hist.edges().front() << ", " 
         << merged_hist.edges().back() << "]" << endl;
    
    // Merge remaining histograms
    for (size_t i = 1; i < state_files.size(); i++) {
        ifstream infile(state_files[i], ios::binary);
        if (!infile) {
            cerr << "Warning: Cannot open " << state_files[i] << ", skipping" << endl;
            continue;
        }
        
        SimpleHist temp_hist(0.0, 1.0, 1); // Dummy initialization
        temp_hist.deserialize(infile);
        infile.close();
        
        try {
            merged_hist.merge(temp_hist);
            cout << "Merged: " << state_files[i] << endl;
        } catch (const exception& e) {
            cerr << "Error merging " << state_files[i] << ": " << e.what() << endl;
            return false;
        }
    }
    
    return true;
}

// Merge AverageAndError objects from multiple state files
bool merge_cross_sections(const vector<string>& state_files, 
                         const string& var_name,
                         AverageAndError& merged) {
    if (state_files.empty()) {
        cerr << "Error: No state files to merge" << endl;
        return false;
    }
    
    merged = AverageAndError(); // Reset
    
    for (size_t i = 0; i < state_files.size(); i++) {
        ifstream infile(state_files[i], ios::binary);
        if (!infile) {
            cerr << "Warning: Cannot open " << state_files[i] << ", skipping" << endl;
            continue;
        }
        
        AverageAndError temp;
        temp.deserialize(infile);
        infile.close();
        
        merged.merge(temp);
    }
    
    cout << "Merged " << var_name << " from " << state_files.size() << " files" << endl;
    cout << "  Sum: " << merged.sum() << " +- " << merged.error_on_sum() << endl;
    cout << "  Entries: " << merged.n() << endl;
    
    return true;
}

// Write header with merge information
void write_merge_header(ofstream& fout, const string& output_dir, int njobs) {
    fout << "# Merged results from parallel EVENT2 run" << endl;
    fout << "# Source directory: " << output_dir << endl;
    fout << "# Number of jobs merged: " << njobs << endl;
    fout << "# " << endl;
}

// Print usage information
void print_usage(const char* program_name) {
    cout << "Usage: " << program_name << " <output_dir> <result_prefix>" << endl;
    cout << endl;
    cout << "Merge parallel EVENT2 results from binary state files" << endl;
    cout << endl;
    cout << "Arguments:" << endl;
    cout << "  output_dir      Directory containing job_XXXX subdirectories" << endl;
    cout << "  result_prefix   Prefix of result files to merge (e.g., 'thetag_LO')" << endl;
    cout << endl;
    cout << "Example:" << endl;
    cout << "  " << program_name << " parallel_run_001 thetag_LO" << endl;
    cout << endl;
    cout << "This will merge all job_XXXX/thetag_LO.dat.state files and write to:" << endl;
    cout << "  parallel_run_001/merged_thetag_LO.dat" << endl;
    cout << endl;
    cout << "State files must be created by analyses using serialize() methods." << endl;
    cout << "See doc/MERGE_RESULTS.md for details." << endl;
}

int main(int argc, char** argv) {
    // Parse command line
    if (argc != 3) {
        print_usage(argv[0]);
        return 1;
    }
    
    string output_dir = argv[1];
    string result_prefix = argv[2];
    
    cout << "========================================" << endl;
    cout << "EVENT2 Parallel Results Merger" << endl;
    cout << "========================================" << endl;
    cout << "Output directory: " << output_dir << endl;
    cout << "Result prefix:    " << result_prefix << endl;
    cout << "========================================" << endl;
    cout << endl;
    
    // Check output directory exists
    if (!directory_exists(output_dir)) {
        cerr << "Error: Output directory does not exist: " << output_dir << endl;
        return 1;
    }
    
    // Find all job directories
    vector<string> job_dirs = find_job_directories(output_dir);
    if (job_dirs.empty()) {
        cerr << "Error: No job directories found in " << output_dir << endl;
        cerr << "Expected directories named job_0000, job_0001, etc." << endl;
        return 1;
    }
    
    cout << "Found " << job_dirs.size() << " job directories:" << endl;
    for (const auto& dir : job_dirs) {
        cout << "  " << dir << endl;
    }
    cout << endl;
    
    // Find all state files for this result prefix
    string state_suffix = ".dat.state";
    vector<string> state_files;
    
    for (const auto& job_dir : job_dirs) {
        string state_file = job_dir + "/" + result_prefix + state_suffix;
        if (file_exists(state_file)) {
            state_files.push_back(state_file);
        } else {
            cerr << "Warning: State file not found: " << state_file << endl;
        }
    }
    
    if (state_files.empty()) {
        cerr << "Error: No state files found with prefix '" << result_prefix << "'" << endl;
        cerr << "Looking for files like: job_XXXX/" << result_prefix << state_suffix << endl;
        cerr << endl;
        cerr << "Make sure your analysis calls histogram.serialize(ofstream) to create state files." << endl;
        return 1;
    }
    
    cout << "Found " << state_files.size() << " state files to merge" << endl;
    cout << endl;
    
    // Merge histograms
    cout << "Merging histograms..." << endl;
    SimpleHist merged_hist(0.0, 1.0, 1); // Dummy initialization
    
    if (!merge_histograms(state_files, merged_hist)) {
        cerr << "Error: Failed to merge histograms" << endl;
        return 1;
    }
    
    cout << endl;
    cout << "Merge complete!" << endl;
    cout << "  Total entries: " << merged_hist.total_entries() << endl;
    cout << "  Integral: " << merged_hist.integral() 
         << " +- " << merged_hist.integral_error() << endl;
    cout << endl;
    
    // Write merged result
    string output_file = output_dir + "/merged_" + result_prefix + ".dat";
    ofstream fout(output_file);
    if (!fout) {
        cerr << "Error: Cannot create output file: " << output_file << endl;
        return 1;
    }
    
    write_merge_header(fout, output_dir, state_files.size());
    
    fout << "# Merged histogram:" << endl;
    fout << "# " << endl;
    merged_hist.output(fout);
    fout.close();
    
    cout << "Merged result written to: " << output_file << endl;
    cout << endl;
    
    // Also write binary state file for potential re-merging
    string output_state = output_dir + "/merged_" + result_prefix + ".dat.state";
    ofstream state_out(output_state, ios::binary);
    if (state_out) {
        merged_hist.serialize(state_out);
        state_out.close();
        cout << "Binary state saved to: " << output_state << endl;
    }
    
    cout << "========================================" << endl;
    cout << "Merge successful!" << endl;
    cout << "========================================" << endl;
    
    return 0;
}
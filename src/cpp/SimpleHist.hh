#ifndef __SIMPLEHIST_HH__
#define __SIMPLEHIST_HH__

#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <iostream>
#include <iomanip>
#include "AverageAndError.hh"

/// Simple histogram class for differential cross-section calculations
/// Uses AverageAndError for proper statistical error handling
class SimpleHist {
public:
  /// Constructor with uniform binning
  /// \param xmin    lower edge of histogram
  /// \param xmax    upper edge of histogram  
  /// \param nbins   number of bins
  SimpleHist(double xmin, double xmax, unsigned int nbins)
    : _xmin(xmin), _xmax(xmax), _nbins(nbins),
      _bin_width((xmax - xmin) / nbins),
      _bins(nbins) {
    if (xmax <= xmin) {
      std::cerr << "SimpleHist: xmax must be > xmin" << std::endl;
    }
    if (nbins == 0) {
      std::cerr << "SimpleHist: nbins must be > 0" << std::endl;
    }
  }

  /// Add an entry to the histogram
  /// \param x       value to histogram
  /// \param weight  weight of the entry
  void add_entry(double x, double weight = 1.0) {
    int bin = get_bin(x);
    if (bin >= 0 && bin < (int)_nbins) {
      _bins[bin].add_entry(weight);
    }
  }

  /// Get bin content (sum of weights)
  double bin_content(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _bins[i].sum();
  }

  /// Get bin error (statistical)
  double bin_error(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return const_cast<AverageAndError&>(_bins[i]).error_on_sum();
  }

  /// Get number of entries in bin
  unsigned int bin_entries(unsigned int i) const {
    if (i >= _nbins) return 0;
    return _bins[i].n_entries();
  }

  /// Get bin center
  double bin_center(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _xmin + (i + 0.5) * _bin_width;
  }

  /// Get bin lower edge
  double bin_lower_edge(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _xmin + i * _bin_width;
  }

  /// Get bin upper edge
  double bin_upper_edge(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _xmin + (i + 1) * _bin_width;
  }

  /// Get differential cross section (content / bin_width)
  double bin_diff_xsec(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _bins[i].sum() / _bin_width;
  }

  /// Get error on differential cross section
  double bin_diff_xsec_error(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return const_cast<AverageAndError&>(_bins[i]).error_on_sum() / _bin_width;
  }

  /// Get number of bins
  unsigned int n_bins() const { return _nbins; }

  /// Get total number of entries
  unsigned int total_entries() const {
    unsigned int total = 0;
    for (unsigned int i = 0; i < _nbins; i++) {
      total += _bins[i].n_entries();
    }
    return total;
  }

  /// Get integral (sum of all bin contents multiplied by bin width)
  double integral() const {
    double total = 0.0;
    for (unsigned int i = 0; i < _nbins; i++) {
      total += _bins[i].sum() * _bin_width;
    }
    return total;
  }
  
  /// Get error on integral
  double integral_error() const {
    double total_err2 = 0.0;
    for (unsigned int i = 0; i < _nbins; i++) {
      double err = const_cast<AverageAndError&>(_bins[i]).error_on_sum();
      total_err2 += (err * _bin_width) * (err * _bin_width);
    }
    return std::sqrt(total_err2);
  }

  /// Reset histogram
  void reset() {
    for (unsigned int i = 0; i < _nbins; i++) {
      _bins[i] = AverageAndError();
    }
  }

  /// Output histogram to stream
  void output(std::ostream &os, const std::string &comment_prefix = "# ") const {
    os << comment_prefix << "Histogram: [" << _xmin << ", " << _xmax 
       << "] with " << _nbins << " bins" << std::endl;
    os << comment_prefix << "Total entries: " << total_entries() 
       << ", Integral: " << integral() << std::endl;
    os << comment_prefix << std::endl;
    os << comment_prefix << std::setw(14) << "bin_low_edge"
       << std::setw(15) << "bin_center"
       << std::setw(15) << "bin_up_edge"
       << std::setw(15) << "bin_value"
       << std::setw(15) << "error" << std::endl;
    
    for (unsigned int i = 0; i < _nbins; i++) {
      if (_bins[i].n_entries() > 0) {  // Only print non-empty bins
        os << std::setw(14) << std::scientific << std::setprecision(6)
           << bin_lower_edge(i)
           << std::setw(15) << bin_center(i)
           << std::setw(15) << bin_upper_edge(i)
           << std::setw(15) << bin_diff_xsec(i)
           << std::setw(15) << bin_diff_xsec_error(i) << std::endl;
      }
    }
  }

  /// Scale histogram by a constant factor
  void scale(double factor) {
    // Note: AverageAndError doesn't support scaling directly
    // This would require storing scaled values separately
    // For now, we don't implement scaling with AverageAndError
    std::cerr << "Warning: scale() not implemented with AverageAndError" << std::endl;
  }
  
  /// Get access to underlying AverageAndError for a bin
  const AverageAndError& bin_avg_and_error(unsigned int i) const {
    static AverageAndError empty;
    if (i >= _nbins) return empty;
    return _bins[i];
  }

protected:
  /// Find bin index for value x (-1 if underflow, _nbins if overflow)
  int get_bin(double x) const {
    if (x < _xmin) return -1;
    if (x >= _xmax) return _nbins;
    return (int)((x - _xmin) / _bin_width);
  }

  double _xmin, _xmax;
  unsigned int _nbins;
  double _bin_width;
  std::vector<AverageAndError> _bins;  // One AverageAndError per bin
};

#endif // __SIMPLEHIST_HH__
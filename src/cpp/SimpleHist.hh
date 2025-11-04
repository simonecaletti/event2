#ifndef __SIMPLEHIST_HH__
#define __SIMPLEHIST_HH__

#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include "AverageAndError.hh"

/// Simple histogram class for differential cross-section calculations
/// Uses AverageAndError for proper statistical error handling
/// Supports uniform binning (linear or log), and custom binning
class SimpleHist {
public:
  /// Constructor with uniform linear binning
  /// \param xmin    lower edge of histogram
  /// \param xmax    upper edge of histogram  
  /// \param nbins   number of bins
  SimpleHist(double xmin, double xmax, unsigned int nbins)
    : _xmin(xmin), _xmax(xmax), _nbins(nbins),
      _bins(nbins), _edges(nbins + 1),
      _uniform_binning(true), _log_binning(false) {
    if (xmax <= xmin) {
      std::cerr << "SimpleHist: xmax must be > xmin" << std::endl;
    }
    if (nbins == 0) {
      std::cerr << "SimpleHist: nbins must be > 0" << std::endl;
    }
    // Create uniform linear edges
    double bin_width = (xmax - xmin) / nbins;
    for (unsigned int i = 0; i <= nbins; i++) {
      _edges[i] = xmin + i * bin_width;
    }
  }

  /// Constructor with uniform logarithmic binning
  /// \param xmin      lower edge of histogram (must be > 0)
  /// \param xmax      upper edge of histogram
  /// \param nbins     number of bins
  /// \param log_bins  if true, use logarithmic spacing
  SimpleHist(double xmin, double xmax, unsigned int nbins, bool log_bins)
    : _xmin(xmin), _xmax(xmax), _nbins(nbins),
      _bins(nbins), _edges(nbins + 1),
      _uniform_binning(true), _log_binning(log_bins) {
    if (xmax <= xmin) {
      std::cerr << "SimpleHist: xmax must be > xmin" << std::endl;
    }
    if (nbins == 0) {
      std::cerr << "SimpleHist: nbins must be > 0" << std::endl;
    }
    if (log_bins && xmin <= 0) {
      std::cerr << "SimpleHist: for log binning, xmin must be > 0" << std::endl;
    }
    
    if (log_bins) {
      // Create uniform logarithmic edges
      double log_xmin = std::log(xmin);
      double log_xmax = std::log(xmax);
      double log_bin_width = (log_xmax - log_xmin) / nbins;
      for (unsigned int i = 0; i <= nbins; i++) {
        _edges[i] = std::exp(log_xmin + i * log_bin_width);
      }
    } else {
      // Create uniform linear edges
      double bin_width = (xmax - xmin) / nbins;
      for (unsigned int i = 0; i <= nbins; i++) {
        _edges[i] = xmin + i * bin_width;
      }
    }
  }

  /// Constructor with custom binning (variable bin widths)
  /// \param edges   vector of bin edges (size = nbins + 1)
  ///                must be in ascending order
  SimpleHist(const std::vector<double>& edges)
    : _nbins(edges.size() - 1),
      _bins(edges.size() - 1),
      _edges(edges),
      _uniform_binning(false), _log_binning(false) {
    if (edges.size() < 2) {
      std::cerr << "SimpleHist: need at least 2 edges (1 bin)" << std::endl;
      _nbins = 0;
      return;
    }
    // Check that edges are in ascending order
    for (size_t i = 1; i < edges.size(); i++) {
      if (edges[i] <= edges[i-1]) {
        std::cerr << "SimpleHist: edges must be in strictly ascending order" << std::endl;
        std::cerr << "  edges[" << i-1 << "] = " << edges[i-1] 
                  << ", edges[" << i << "] = " << edges[i] << std::endl;
      }
    }
    _xmin = edges.front();
    _xmax = edges.back();
  }

  /// Add an entry to the histogram
  /// Directly stores differential cross section (weight / bin_width)
  /// \param x       value to histogram
  /// \param weight  weight of the entry
  void add_entry(double x, double weight = 1.0) {
    int bin = get_bin(x);
    if (bin >= 0 && bin < (int)_nbins) {
      double bin_width = _edges[bin + 1] - _edges[bin];
      _bins[bin].add_entry(weight / bin_width);
    }
  }

  /// Get bin area (differential cross section * bin_width)
  double bin_area(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    double bin_width = _edges[i + 1] - _edges[i];
    return _bins[i].sum() * bin_width;
  }

  /// Get error on bin area
  double bin_area_error(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    double bin_width = _edges[i + 1] - _edges[i];
    return const_cast<AverageAndError&>(_bins[i]).error_on_sum() * bin_width;
  }

  /// Get number of entries in bin
  unsigned int bin_entries(unsigned int i) const {
    if (i >= _nbins) return 0;
    return _bins[i].n_entries();
  }

  /// Get bin center (geometric mean for log bins, arithmetic mean otherwise)
  double bin_center(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    if (_log_binning && _uniform_binning) {
      // For log binning, use geometric mean
      return std::sqrt(_edges[i] * _edges[i + 1]);
    } else {
      // For linear binning (uniform or custom), use arithmetic mean
      return 0.5 * (_edges[i] + _edges[i + 1]);
    }
  }

  /// Get bin lower edge
  double bin_lower_edge(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _edges[i];
  }

  /// Get bin upper edge
  double bin_upper_edge(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _edges[i + 1];
  }

  /// Get bin width
  double bin_width(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _edges[i + 1] - _edges[i];
  }

  /// Get differential cross section (stored directly in bins)
  double bin_diff_xsec(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return _bins[i].sum();
  }

  /// Get error on differential cross section
  double bin_diff_xsec_error(unsigned int i) const {
    if (i >= _nbins) return 0.0;
    return const_cast<AverageAndError&>(_bins[i]).error_on_sum();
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

  /// Get integral (sum of all bin areas)
  double integral() const {
    double total = 0.0;
    for (unsigned int i = 0; i < _nbins; i++) {
      total += bin_area(i);
    }
    return total;
  }
  
  /// Get error on integral
  double integral_error() const {
    double total_err2 = 0.0;
    for (unsigned int i = 0; i < _nbins; i++) {
      double err = bin_area_error(i);
      total_err2 += err * err;
    }
    return std::sqrt(total_err2);
  }

  /// Check if using uniform binning
  bool is_uniform_binning() const { return _uniform_binning; }
  
  /// Check if using logarithmic binning
  bool is_log_binning() const { return _log_binning; }

  /// Reset histogram
  void reset() {
    for (unsigned int i = 0; i < _nbins; i++) {
      _bins[i] = AverageAndError();
    }
  }

  /// Output histogram to stream
  void output(std::ostream &os, const std::string &comment_prefix = "# ") const {
    os << comment_prefix << "Histogram: [" << _xmin << ", " << _xmax 
       << "] with " << _nbins << " bins";
    if (_uniform_binning && _log_binning) {
      os << " (uniform log spacing)";
    } else if (_uniform_binning) {
      os << " (uniform linear spacing)";
    } else {
      os << " (custom binning)";
    }
    os << std::endl;
    os << comment_prefix << "Total entries: " << total_entries() 
       << ", Integral: " << integral() << " +/- " << integral_error() << std::endl;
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

  /// Get vector of bin edges
  const std::vector<double>& edges() const { return _edges; }

  /// Merge another SimpleHist into this one
  /// Histograms must have compatible binning (same edges)
  void merge(const SimpleHist& other) {
    // Check compatibility
    if (_nbins != other._nbins) {
      throw std::runtime_error("Cannot merge histograms: different number of bins");
    }
    if (std::abs(_xmin - other._xmin) > 1e-10 || std::abs(_xmax - other._xmax) > 1e-10) {
      throw std::runtime_error("Cannot merge histograms: different x range");
    }
    // Check that edges match
    for (unsigned int i = 0; i <= _nbins; i++) {
      if (std::abs(_edges[i] - other._edges[i]) > 1e-10) {
        throw std::runtime_error("Cannot merge histograms: incompatible bin edges");
      }
    }
    
    // Merge each bin
    for (unsigned int i = 0; i < _nbins; i++) {
      _bins[i].merge(other._bins[i]);
    }
  }

  /// Serialize histogram to binary stream
  void serialize(std::ostream& os) const {
    // Write metadata
    os.write(reinterpret_cast<const char*>(&_xmin), sizeof(_xmin));
    os.write(reinterpret_cast<const char*>(&_xmax), sizeof(_xmax));
    os.write(reinterpret_cast<const char*>(&_nbins), sizeof(_nbins));
    os.write(reinterpret_cast<const char*>(&_uniform_binning), sizeof(_uniform_binning));
    os.write(reinterpret_cast<const char*>(&_log_binning), sizeof(_log_binning));
    
    // Write edges
    for (unsigned int i = 0; i <= _nbins; i++) {
      os.write(reinterpret_cast<const char*>(&_edges[i]), sizeof(_edges[i]));
    }
    
    // Write bin data
    for (unsigned int i = 0; i < _nbins; i++) {
      _bins[i].serialize(os);
    }
  }

  /// Deserialize histogram from binary stream
  void deserialize(std::istream& is) {
    // Read metadata
    is.read(reinterpret_cast<char*>(&_xmin), sizeof(_xmin));
    is.read(reinterpret_cast<char*>(&_xmax), sizeof(_xmax));
    is.read(reinterpret_cast<char*>(&_nbins), sizeof(_nbins));
    is.read(reinterpret_cast<char*>(&_uniform_binning), sizeof(_uniform_binning));
    is.read(reinterpret_cast<char*>(&_log_binning), sizeof(_log_binning));
    
    // Resize vectors
    _edges.resize(_nbins + 1);
    _bins.resize(_nbins);
    
    // Read edges
    for (unsigned int i = 0; i <= _nbins; i++) {
      is.read(reinterpret_cast<char*>(&_edges[i]), sizeof(_edges[i]));
    }
    
    // Read bin data
    for (unsigned int i = 0; i < _nbins; i++) {
      _bins[i].deserialize(is);
    }
  }

  /// Write histogram state to text stream (for debugging)
  void write_state(std::ostream& os, const std::string& hist_name = "histogram") const {
    os << "HISTOGRAM " << hist_name << std::endl;
    os << "xmin=" << _xmin << " xmax=" << _xmax << " nbins=" << _nbins << std::endl;
    os << "uniform_binning=" << _uniform_binning << " log_binning=" << _log_binning << std::endl;
    
    // Write edges
    os << "EDGES";
    for (unsigned int i = 0; i <= _nbins; i++) {
      os << " " << _edges[i];
    }
    os << std::endl;
    
    // Write bin states
    for (unsigned int i = 0; i < _nbins; i++) {
      os << "BIN " << i << " ";
      _bins[i].write_state(os, "");
    }
  }

protected:
  /// Find bin index for value x (-1 if underflow, _nbins if overflow)
  int get_bin(double x) const {
    if (x < _xmin) return -1;
    if (x >= _xmax) return _nbins;
    
    // For uniform binning, use fast calculation
    if (_uniform_binning && !_log_binning) {
      double bin_width = (_xmax - _xmin) / _nbins;
      return (int)((x - _xmin) / bin_width);
    } else if (_uniform_binning && _log_binning) {
      double log_x = std::log(x);
      double log_xmin = std::log(_xmin);
      double log_xmax = std::log(_xmax);
      double log_bin_width = (log_xmax - log_xmin) / _nbins;
      return (int)((log_x - log_xmin) / log_bin_width);
    } else {
      // For custom binning, use binary search
      auto it = std::upper_bound(_edges.begin(), _edges.end(), x);
      if (it == _edges.begin()) return -1;
      if (it == _edges.end()) return _nbins;
      return std::distance(_edges.begin(), it) - 1;
    }
  }

  double _xmin, _xmax;
  unsigned int _nbins;
  std::vector<AverageAndError> _bins;     // One AverageAndError per bin
  std::vector<double> _edges;              // Bin edges (size = _nbins + 1)
  bool _uniform_binning;                   // True for uniform spacing
  bool _log_binning;                       // True for logarithmic spacing
};

#endif // __SIMPLEHIST_HH__
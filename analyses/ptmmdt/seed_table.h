#ifndef __SEED_TABLE_H__
#define __SEED_TABLE_H__

// Seed table for random number generator
// Contains pairs of seeds for different random sequences
// Usage: seed1 = __seed_table[2*rseq-2], seed2 = __seed_table[2*rseq-1]

static const int __seed_table[] = {
  // rseq=1
  12345, 67890,
  // rseq=2
  24680, 13579,
  // rseq=3
  11111, 22222,
  // rseq=4
  33333, 44444,
  // rseq=5
  55555, 66666,
  // rseq=6
  77777, 88888,
  // rseq=7
  99999, 10101,
  // rseq=8
  20202, 30303,
  // rseq=9
  40404, 50505,
  // rseq=10
  60606, 70707,
  // rseq=11
  80808, 90909,
  // rseq=12
  11223, 34455,
  // rseq=13
  66778, 89900,
  // rseq=14
  12321, 23432,
  // rseq=15
  34543, 45654,
  // rseq=16
  56765, 67876,
  // rseq=17
  78987, 89098,
  // rseq=18
  90109, 10210,
  // rseq=19
  21321, 32432,
  // rseq=20
  43543, 54654
};

#endif // __SEED_TABLE_H__
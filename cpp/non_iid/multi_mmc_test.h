#pragma once
#include "../shared/utils.h"
#include <limits>

#define D_MMC 16
#ifndef MAX_ENTRIES     // overridable only so tests can force the dictionary cap with small inputs
#define MAX_ENTRIES 100000
#endif

static double binaryMultiMMCPredictionEstimate(const uint8_t *S, long L, const int verbose, const char *label)
{

   long scoreboard[D_MMC] = {0};
   long *binaryDict[D_MMC];
   long winner = 0;
   long curWinner;
   long curRunOfCorrects = 0;
   long maxRunOfCorrects = 0;
   long correctCount = 0;
   long j, d, i;
   uint32_t curPattern=0;
   long dictElems[D_MMC] = {0};

   assert(L>3);
   assert(D_MMC < 31); //D+1 < 32 to make the bit shifts well defined

   //Initialize the predictors
   for(j=0; j< D_MMC; j++) {
      //For a length m prefix, we need 2^m sets of length 2 arrays.
      //Here, j+1 is the length of the prefix, so we need 2^(j+1) prefixes, or 2*2^(j+1) = 2^(j+2) storage total.
      //Note: 2^(j+2) = 1<<(j+2).
      binaryDict[j] = new long[1U<<(j+2)];
      memset(binaryDict[j], 0, sizeof(long)*(1U<<(j+2)));
   }

   // initialize MMC counts
   for(d=0; d<D_MMC; d++) {
      curPattern = ((curPattern << 1) | (S[d]&1));

      //This is necessarily the first symbol of this length
      (BINARYDICTLOC(d+1, curPattern))[S[d+1]&1] = 1;
      dictElems[d] = 1;
   }

   
   //In C, arrays are 0 indexed.
   //i is the index of the new symbol to be predicted
   for(i=2; i<L; i++) {
      bool found_x = false;

      curWinner = winner;
      curPattern = 0;

      //d+1 is the number of symbols used by the predictor
      for(d=0; (d<D_MMC) && (d<=i-2); d++) {
         uint8_t curPrediction = 2;
         long curCount;
         long *binaryDictEntry;

         //Add S[i-d-1] to the start of curPattern
         curPattern = (curPattern | (((uint32_t)(S[i-d-1]&1))<<d));
         //curPattern should contain the d-tuple (S[i-d-1] ... S[i-1])

         binaryDictEntry = BINARYDICTLOC(d+1, curPattern);

         // check if the prefix x has been previously seen. If the prefix x has not occurred,
         // then do not make a prediction for current d and larger d's
         // as well, since it will not occur for them either. In other words,
         // prediction is NULL, so do not update the scoreboard.
         // Note that found_x is meaningless on the first round, but for that round d==0.
         // All future rounds use a meaningful found_x
         if((d == 0) || found_x) {
            //For the prediction, curPrediction is the max across all pairs (there are only 2 symbols here!)
            if((binaryDictEntry[0] > binaryDictEntry[1])) {
               curPrediction = 0;
               curCount = binaryDictEntry[0];
            } else {
               curPrediction = 1;
               curCount = binaryDictEntry[1];
            }

            if(curCount == 0) found_x = false;
            else found_x = true;
         }

         if(found_x) {
            // x is present as a prefix.
            // Check to see if the current prediction is correct.
            if(curPrediction == S[i]) {
               // prediction is correct, update scoreboard and (the next round's) winner
               scoreboard[d]++;
               if(scoreboard[d] >= scoreboard[winner]) winner = d;

               //If the best predictor was previously d, increment the relevant counters
               if(d == curWinner){
                  correctCount++;
                  curRunOfCorrects++;
                  if(curRunOfCorrects > maxRunOfCorrects) maxRunOfCorrects = curRunOfCorrects;
               }
            } else if(d == curWinner) {
               //This prediction was wrong;
               //If the best predictor was previously d, zero the run length counter
               curRunOfCorrects = 0;
            }

            //Now check to see in (x,y) needs to be counted or (x,y) added to the dictionary
            if(binaryDictEntry[S[i]&1] != 0) {
               //The (x,y) tuple has already been encountered.
               //Increment the existing entry
               binaryDictEntry[S[i]&1]++;
            } else if(dictElems[d] < MAX_ENTRIES) {
               //The x prefix has been encountered, but not (x,y)
               //We're allowed to make a new entry. Do so.
               binaryDictEntry[S[i]&1]=1;
               dictElems[d]++;
            }
         } else if(dictElems[d] < MAX_ENTRIES) {
            //We didn't find the x prefix, so (x,y) surely can't have occurred.
            //We're allowed to make a new entry. Do so.
            binaryDictEntry[S[i]&1]=1;
            dictElems[d]++;
         }
      }
   }

   for(j=0; j<D_MMC; j++) {
      delete[](binaryDict[j]);
      binaryDict[j] = NULL;
   }

   return(predictionEstimate(correctCount, L-2, maxRunOfCorrects, 2, "MultiMMC", verbose, label));
}

// Section 6.3.9 - MultiMMC Prediction Estimate
/* This implementation of the MultiMMC test is a based on NIST's really cleaver implementation,
 * which interleaves the predictions and updates. This makes optimization much easier.
 * It's opaque why it works correctly (in particular, the first few symbols are added in a different
 * order than in the reference implementation), but once the initialization is performed, the rest of the
 * operations are done in the correct order.
 * The general observations that explains why this approach works are that
 * 1) each prediction that could succeed (i.e., ignoring some of the early predictions that must fail due
 *    to lack of strings of the queried length) must occur only after all the correct (x,y) tuples for that
 *    length have been processed. One is free to reorder otherwise.
 * 2) If there is a distinct string of length n, then this induces corresponding unique strings of all
 *    lengths greater than n. We track all string lengths independently (thus conceptually, we
 *    could run out of a short-string length prior to a long string length, thus erroneously not add
 *    some long string to the dictionary after no longer looking for a string to the dictionary when
 *    we should have), this can't happen in practice because we add strings from shortest to longest.
 */

//The counts the prediction estimate is computed from.
struct MultiMMCCounts {
    long C;             // correct predictions by the winning predictor
    long N;             // number of predictions
    long max_run_len;   // longest run of correct predictions
};

/* The dictionaries of the literal MultiMMC test: at each depth d (prefixes of length d+1), every prefix x
 * seen so far and, for each next symbol y seen after it, the count of (x,y). These were previously kept as
 * one std::map<prefix, PostfixDictionary> per depth, about 170 bytes of heap per (x,y) entry (~237 MiB for
 * 1M random 8-bit samples). This class keeps the same contents in flat tables:
 *
 *  - A prefix is not copied: its record holds the offset of its first occurrence in the data, and
 *    keys are compared with memcmp against the data itself.
 *  - Each record holds its first next-symbol count inline (with random data ~93% of prefixes only
 *    ever have one). Further next symbols go in a small shared hash table keyed by (depth, record, symbol).
 *  - Per depth, an open-addressing (linear probing) index of 4-byte slots points into a dense record
 *    array. A slot packs (record index + 1) in its low 17 bits and a 15-bit hash fingerprint above,
 *    so most probes that are not the key are rejected without touching the record. Most lookups in
 *    this test miss, so the index is kept sparse (MMC_INDEX_LOAD_PCT); that costs only 4 bytes a slot.
 *  - Everything is sized up front from the dictionary cap (MAX_ENTRIES per depth), so the prefix
 *    tables never rehash.
 * Lookups only ever ask for exact keys and never iterate, so the hash function and table layout cannot
 * affect the result.
 *
 * T is the unsigned type of the data offsets and counts, which are at most len. uint32_t (16-byte records)
 * covers inputs of up to 2^32-1 samples; uint64_t (32-byte records) covers longer ones.
 */
#ifndef MMC_INDEX_LOAD_PCT
#define MMC_INDEX_LOAD_PCT 80   // maximum fill of each depth's index; 80 => 131,072 slots (512 KiB) per depth
#endif

#ifdef MMC_COUNT_EDGE
static long g_mmcEdgeHits = 0;  // tests only: times the "shorter prefix missing, longer present" case occurred
#endif

template <typename T>
class MultiMMCIndexedTables {
public:
    static const unsigned REC_BITS = 17;        // record index + 1 must fit in this many bits
    static const uint32_t REC_MASK = (1U << REC_BITS) - 1;
    static_assert(MAX_ENTRIES < (1L << REC_BITS) - 1, "MAX_ENTRIES too large for the index slot format");
    static_assert(D_MMC <= 16, "the pair key packs the depth into 4 bits");
    static_assert(std::numeric_limits<T>::is_integer && !std::numeric_limits<T>::is_signed, "T must be an unsigned integer type");

    struct Record {
        T pos;                  // offset of this prefix's first occurrence in the data
        T bestCount;            // PostfixDictionary::curBest
        T firstCount;           // count of the first next symbol seen after this prefix
        uint8_t bestSym;        // PostfixDictionary::curPrediction
        uint8_t firstSym;       // the first next symbol seen after this prefix
    };

    MultiMMCIndexedTables(const uint8_t *data, long len) : data(data) {
        cap = (len < MAX_ENTRIES) ? len : MAX_ENTRIES;  // prefixes per depth <= entries[d] <= MAX_ENTRIES
        if(cap < 1) cap = 1;
        nslots = 1;
        while((double)nslots * MMC_INDEX_LOAD_PCT < (double)cap * 100.0) nslots <<= 1;
        mask = nslots - 1;
        slots.assign((size_t)D_MMC * nslots, 0);
        recs.resize((size_t)D_MMC * cap);
        for(int d = 0; d < D_MMC; d++) nrec[d] = 0;
        pairs.assign(1024, Pair());
        pairMask = 1023;
        pairCount = 0;
    }

    //Hash of a prefix, built one symbol at a time from its last symbol backwards (FNV-1a then a final mix),
    //so the hash of data[p..p+d] can be extended to data[p-1..p+d] for the next depth.
    static uint64_t hashStart() { return 0xcbf29ce484222325ULL; }
    static uint64_t hashExtend(uint64_t h, uint8_t sym) { return (h ^ sym) * 0x100000001b3ULL; }
    static uint64_t mix(uint64_t k) {
#ifdef MMC_TEST_CONSTANT_HASH
        return 0;   // tests only: every key collides, so lookups rely entirely on probing and memcmp
#endif
        k ^= k >> 33; k *= 0xff51afd7ed558ccdULL;
        k ^= k >> 33; k *= 0xc4ceb9fe1a85ec53ULL;
        k ^= k >> 33;
        return k;
    }

    //Find the record for the length d+1 prefix starting at data[p] (hash hh = mix(...)). Returns its index,
    //or -1 with *emptySlot set to where it would be inserted.
    long find(int d, long p, uint64_t hh, size_t *emptySlot) const {
        const uint32_t *S = &slots[(size_t)d * nslots];
        const uint32_t fp = (uint32_t)(hh >> (64 - (32 - REC_BITS)));
        size_t s = (size_t)hh & mask;
        for(;;) {
            const uint32_t v = S[s];
            if(v == 0) { *emptySlot = s; return -1; }
            if((v >> REC_BITS) == fp) {
                const long r = (long)(v & REC_MASK) - 1;
                if(memcmp(data + recs[(size_t)d * cap + r].pos, data + p, d + 1) == 0) return r;
            }
            s = (s + 1) & mask;
        }
    }

    //Add the prefix starting at data[p] (known absent; emptySlot from find), with next symbol `sym` seen once.
    //Equivalent to creating an empty PostfixDictionary and calling incrementPostfix(sym, true).
    long insert(int d, long p, uint64_t hh, size_t emptySlot, uint8_t sym) {
        const long r = nrec[d]++;
        assert(r < cap);
        Record &R = recs[(size_t)d * cap + r];
        R.pos = (T)p;
        R.bestCount = R.firstCount = 1;
        R.bestSym = R.firstSym = sym;
        slots[(size_t)d * nslots + emptySlot] = ((uint32_t)(hh >> (64 - (32 - REC_BITS))) << REC_BITS) | (uint32_t)(r + 1);
        return r;
    }

    const Record &record(int d, long r) const { return recs[(size_t)d * cap + r]; }

    //PostfixDictionary::incrementPostfix for record r at depth d: same counting and the same tie-break.
    bool incrementPostfix(int d, long r, uint8_t sym, bool makeNew) {
        Record &R = recs[(size_t)d * cap + r];
        T curCount;
        bool newEntry = false;

        if(R.firstSym == sym) {
            curCount = ++R.firstCount;
        } else {
            const uint32_t key = (uint32_t)(r + 1) | ((uint32_t)d << REC_BITS) | ((uint32_t)sym << (REC_BITS + 4));
            size_t s = (size_t)mix(key) & pairMask;
            while((pairs[s].key != 0) && (pairs[s].key != key)) s = (s + 1) & pairMask;
            if(pairs[s].key == key) {
                curCount = ++pairs[s].count;
            } else if(makeNew) {
                newEntry = true;
                pairs[s].key = key;
                pairs[s].count = curCount = 1;
                if(++pairCount * 2 > pairs.size()) growPairs();
            } else {
                return false;
            }
        }

        if((curCount > R.bestCount) || ((curCount == R.bestCount) && (sym > R.bestSym))) {
            R.bestSym = sym;
            R.bestCount = curCount;
        }
        return newEntry;
    }

private:
    struct Pair {
        uint32_t key;       // (record + 1) | depth << 17 | symbol << 21; 0 = empty
        T count;
        Pair() : key(0), count(0) {}
    };

    void growPairs() {
        vector<Pair> old;
        old.swap(pairs);
        pairs.assign(old.size() * 2, Pair());
        pairMask = pairs.size() - 1;
        for(size_t j = 0; j < old.size(); j++) {
            if(old[j].key == 0) continue;
            size_t s = (size_t)mix(old[j].key) & pairMask;
            while(pairs[s].key != 0) s = (s + 1) & pairMask;
            pairs[s] = old[j];
        }
    }

    const uint8_t *data;
    long cap;               // record capacity per depth
    size_t nslots, mask;    // index slots per depth (a power of two)
    vector<uint32_t> slots; // D_MMC indexes of nslots each
    vector<Record> recs;    // D_MMC record arrays of cap each
    long nrec[D_MMC];
    vector<Pair> pairs;     // second and later next symbols, all depths
    size_t pairMask, pairCount;
};

//Steps 1 to 5 of 6.3.9 for literal (non-binary) data, with the dictionaries in MultiMMCIndexedTables<T>.
template <typename T>
static MultiMMCCounts multiMMCCountsIndexed(const uint8_t *data, long len){
    typedef MultiMMCIndexedTables<T> Tables;
    int winner, cur_winner;
    int entries[D_MMC] = {0};
    long i, d, N, C, run_len, max_run_len;
    long scoreboard[D_MMC] = {0};
    size_t emptySlot;

    assert((len >= 3) && ((unsigned long long)len <= (unsigned long long)std::numeric_limits<T>::max()));
    Tables tables(data, len);

    //Step 1
    N = len-2;

    //Step 3
    winner = 0;
    C = 0;
    run_len = 0;
    max_run_len = 0;

    // initialize MMC counts: the prefix data[0..d] followed by data[d+1], at each depth
    for(d = 0; d < D_MMC; d++){
        if(d < N){
            uint64_t h = Tables::hashStart();
            for(long j = d; j >= 0; j--) h = Tables::hashExtend(h, data[j]);
            const uint64_t hh = Tables::mix(h);
            tables.find(d, 0, hh, &emptySlot);
            tables.insert(d, 0, hh, emptySlot, data[d+1]);
            entries[d] = 1;
        }
    }

    // perform predictions
    //i is the index of the new symbol to be predicted
    for (i = 2; i < len; i++){
        bool found_x = false;
        long r = -1;
        uint64_t h = Tables::hashStart();
        cur_winner = winner;

        for(d = 0; (d < D_MMC) && (i-2 >= d); d++) {
            //the prefix x is (data[i-d-1], ..., data[i-1]); extend the hash by its first symbol
            const long p = i-d-1;
            h = Tables::hashExtend(h, data[p]);
            const uint64_t hh = Tables::mix(h);
            const bool lookedUp = (d == 0) || found_x;

            // check if x has been previously seen as a prefix. If the prefix x has not occurred,
            // then do not make a prediction for current d and larger d's
            // as well, since it will not occur for them either. In other words,
            // prediction is NULL, so do not update the scoreboard.
            if(lookedUp) {
                r = tables.find(d, p, hh, &emptySlot);
                found_x = (r >= 0);
            }

            if(found_x){
                // x has occurred; its prediction is the most common next symbol so far
                if(tables.record(d, r).bestSym == data[i]){
                    // prediction is correct, update scoreboard and winner
                    if(++scoreboard[d] >= scoreboard[winner]) winner = d;
                    if(d == cur_winner){
                        C++;
                        if(++run_len > max_run_len) max_run_len = run_len;
                    }
                }
                else if(d == cur_winner) {
                    //This prediction was wrong;
                    //If the best predictor was previously d, zero the run length counter
                    run_len = 0;
                }

                //Now check to see in (x,y) needs to be counted or (x,y) added to the dictionary
                if(tables.incrementPostfix(d, r, data[i], entries[d] < MAX_ENTRIES)) {
                    entries[d]++;
                }
            } else if(entries[d] < MAX_ENTRIES) {
                //Find or create x, then count (x,y); with std::map this was M[d][x].incrementPostfix(data[i], true).
                //If x was just looked up at this depth it is absent. If not (a shorter prefix was missing),
                //x may still be present, so look it up; found_x is deliberately left unchanged, as it was then.
                long existing = -1;
                if(!lookedUp) existing = tables.find(d, p, hh, &emptySlot);
                if(existing >= 0) {
                    tables.incrementPostfix(d, existing, data[i], true);
#ifdef MMC_COUNT_EDGE
                    g_mmcEdgeHits++;
#endif
                } else {
                    tables.insert(d, p, hh, emptySlot, data[i]);
                }
                entries[d]++;
            }
        }
    }

    MultiMMCCounts result = {C, N, max_run_len};
    return result;
}

double multi_mmc_test(uint8_t *data, long len, int alph_size, const int verbose, const char *label){
    MultiMMCCounts counts;

    if(alph_size == 2) return binaryMultiMMCPredictionEstimate(data, len, verbose, label);

    if(len < 3){
        printf("\t*** Warning: not enough samples to run multiMMC test (need more than %d) ***\n", 3);
        return -1.0;
    }

    //Offsets and counts are at most len, so 32 bits are enough for any input of under 2^32 samples.
    if((unsigned long long)len <= (unsigned long long)std::numeric_limits<uint32_t>::max()) counts = multiMMCCountsIndexed<uint32_t>(data, len);
    else counts = multiMMCCountsIndexed<uint64_t>(data, len);

    return(predictionEstimate(counts.C, counts.N, counts.max_run_len, alph_size, "MultiMMC", verbose, label));
}

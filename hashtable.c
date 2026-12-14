/*
 * hash.c - K-MER INDEX (HASH TABLE) AND MOTIF SEARCH
 *
 * BIG PICTURE - WHAT THIS FILE DOES
 *   A "k-mer" is a window of k letters taken from a DNA sequence.
 *   Example with k = 3 on "ACGT":  "ACG" and "CGT".
 *
 *   We want to answer: "where does each k-mer occur?"
 *   To answer quickly we store every k-mer in a HASH TABLE:
 *     - A hash table is a big array of "slots".
 *     - A hash function turns a key (here: the k-mer) into a slot number.
 *     - Looking up a key then means jumping straight to its slot,
 *       instead of checking every item one by one.
 *
 *   Steps of the program:
 *     1. Turn each k-mer into a number (2 bits per base).     -> encode_dna
 *     2. Pick a slot for that number.                         -> hash_function
 *     3. Store it, handling collisions with linear probing.   -> find_slot
 *     4. Grow the table when it gets too full.                -> resize_table
 *     5. Remember every position where each k-mer appears.    -> add_kmer
 *     6. Write a report of all k-mers.                        -> write_kmer_results
 *     7. Search motifs (and their reverse complements).       -> write_motif_table
 *
 * TWO IMPORTANT WORDS
 *   KEY   - the number made from a k-mer (its 2-bit code).
 *   SLOT  - the position in the table array where that key is stored.
 */

#include <stdio.h>     /* printf, fopen, fprintf, fclose, fseek, ftell   */
#include <string.h>    /* strlen, strcmp, strncpy                          */
#include <ctype.h>     /* toupper, isspace                                 */
#include <stdlib.h>    /* calloc, realloc, free, NULL                      */
#include <limits.h>    /* INT_MAX - the largest int the computer can hold  */

#include "read_fasta.h"   /* 'sequence', 'header' and their size limits    */
#include "hash.h"         /* run_motif_search() promise                    */

/* Starting number of slots in the hash table. Must be a power of two,
   because each resize doubles it. */
#define INITIAL_TABLE_SIZE 1024

/*
 * STRUCT = a custom type that groups several related variables.
 * Think of it as a row in a spreadsheet with named columns.
 *
 * struct Occurrence: one single appearance of a k-mer.
 *   record_number - which FASTA record it is in (0, 1, 2, ...)
 *   position      - where in that sequence it starts (0 = first letter)
 *   next          - index of the NEXT occurrence of the same k-mer.
 *                   -1 means "this is the last one".
 *                   Occurrences are stored in one big array and linked
 *                   together like a chain. This is a "linked list" stored
 *                   inside an array.
 */
struct Occurrence
{
    int record_number;
    int position;
    int next;
};

/*
 * struct HashEntry: one slot in the hash table. It represents one
 * DISTINCT k-mer (each different k-mer appears once in the table).
 *   key   - the 2-bit number of this k-mer
 *   first - index of its first occurrence in the occurrences array (-1 = none)
 *   last  - index of its last occurrence (so we can add to the end quickly)
 *   count - how many times this k-mer occurs in total
 *   used  - 1 if this slot holds a k-mer, 0 if it is empty
 */
struct HashEntry
{
    unsigned long long key;
    int first;
    int last;
    int count;
    int used;
};

/* ----- Global variables: shared by every function in this file ----- */

/* Pointer to the hash table. NULL until we create it. 'static' means
   this variable is private to hash.c and invisible to other files. */
static struct HashEntry *table = NULL;

/* Pointer to the big array of occurrences, and how many it can hold. */
static struct Occurrence *occurrences = NULL;
static size_t occurrence_capacity = 0;

static int table_size = INITIAL_TABLE_SIZE;  /* number of slots right now  */
static int unique_kmers = 0;                 /* how many different k-mers  */
static int occurrence_count = 0;             /* how many occurrences total */
static int k;                                /* length of each k-mer       */


/* ========================================================================
   FUNCTION 1: encode_dna
   Turns a DNA window (for example "GATT") into one number.
   ======================================================================== */

/* Convert DNA sequence into 2-bit binary encoding.

   WHY 2 BITS? Four letters need four different codes. Two bits give
   exactly four patterns: 00, 01, 10, 11. Each new base is "shifted in"
   at the right-hand end, so the number grows like writing digits.
   Example: "GA" -> G=2 (10), A=0 (00)  -> 10 then 00 -> binary 1000 = 8.
*/

/*
PSEUDOCODE - 2-BIT DNA ENCODING
1. Set the encoded value to zero.
2. Read each DNA base and convert it to uppercase.
3. Assign A=0, C=1, G=2, and T=3.
4. If a base is not A, C, G, or T, reject this window.
5. Shift the current value left by two bits.
6. Add the two-bit code for the current base.
7. Return the final encoded K-mer key.
*/
int encode_dna(const char *dna, int length,
               unsigned long long *key)
{
    int i;                                 /* loop counter                  */
    unsigned long long value = 0;          /* Step 1: start at zero         */

    /* Step 2: go through each base one by one. */
    for (i = 0; i < length; i++)
    {
        /* toupper turns 'a' into 'A'. The (unsigned char) cast avoids
           problems with unusual characters. */
        char base = (char)toupper((unsigned char)dna[i]);
        int code;                          /* the 2-bit number for this base */

        /* Step 3: map the letter to its code.
           The 'if / else if' chain checks one condition at a time. */
        if (base == 'A')
            code = 0;

        else if (base == 'C')
            code = 1;

        else if (base == 'G')
            code = 2;

        else if (base == 'T')
            code = 3;

        /* Step 4: any other character (N, -, a digit...) means this
           window cannot be encoded. 'return 0' ends the function now. */
        else
            return 0;

        /* Steps 5 and 6 in one line:
             value << 2   -> shift the existing bits 2 places left
             | code       -> put the new 2-bit code in the empty spot
           '|' is the bitwise OR operator. */
        value = (value << 2) | code;
    }

    /* Step 7: the '*key' form writes the result back to the caller's
       variable. 'return 1' means "encoding succeeded". */
    *key = value;

    return 1;
}


/* ========================================================================
   FUNCTION 2: hash_function
   Turns a key into a slot number between 0 and table_size - 1.
   ======================================================================== */

/* Hash function: the '%' (modulo) operator gives the remainder after
   division. Example: 10 % 4 = 2. Remainders always fall between 0 and
   (divisor - 1), so they are valid slot numbers. */

/*
PSEUDOCODE - HASH FUNCTION
1. Take the encoded K-mer key.
2. Calculate key modulo the current hash-table size.
3. Return the resulting table index.
*/
int hash_function(unsigned long long key)
{
    /* Step 2: remainder of key divided by table_size.
       The cast to (int) converts the answer back to a normal int. */
    return (int)(key % (unsigned long long)table_size);
}


/* ========================================================================
   FUNCTION 3: find_slot  (LINEAR PROBING)
   Finds the slot where a key lives, or the empty slot where it should go.
   ======================================================================== */

/* Find the hash-table position using linear probing.

   COLLISION: two different keys can give the same slot number.
   LINEAR PROBING: if the slot is taken by another key, try the next
   slot, then the next one, and so on, wrapping around at the end.
*/

/*
PSEUDOCODE - LINEAR PROBING
1. Calculate the initial hash-table index.
2. While the slot is occupied:
   a. If its key matches, return this slot.
   b. Otherwise move to the next slot.
   c. If the end of the table is reached, wrap to slot zero.
3. Return the first empty slot.
*/
int find_slot(unsigned long long key)
{
    /* Step 1: start at the slot the hash function suggests. */
    int slot = hash_function(key);

    /* Step 2: "while" repeats the block as long as the condition is true.
       Here: keep going while the slot is in use. */
    while (table[slot].used == 1)
    {
        /* 2a: is it our key? Then we found it. */
        if (table[slot].key == key)
            return slot;

        /* 2b: otherwise look at the next slot. */
        slot++;

        /* 2c: at the very end, go back to the beginning (wrap around). */
        if (slot == table_size)
            slot = 0;
    }

    /* Step 3: the loop stopped because this slot is empty.
       Either the key is not in the table, or this is where it should go. */
    return slot;
}


/* ========================================================================
   FUNCTION 4: resize_table
   Doubles the table when it becomes too full.
   ======================================================================== */

/* Resize hash table when load factor exceeds 70%.

   LOAD FACTOR = (number of keys stored) / (number of slots).
   A table that is too full makes searching slow, so we double its
   size when the load factor gets above 70%.
*/

/*
PSEUDOCODE - HASH-TABLE RESIZING
1. Save the old table and its size.
2. Double the hash-table size.
3. Allocate a new empty table.
4. If allocation fails, restore the old size and report failure.
5. Reinsert every used entry from the old table into the new table.
6. Free the old table and report success.
*/
int resize_table(void)
{
    int old_size = table_size;            /* Step 1: remember old size      */
    int i;                                /* loop counter                   */

    struct HashEntry *old_table = table;  /* Step 1: remember old table     */

    struct HashEntry *new_table;          /* will point to the new table    */

    /* Safety check: stop before the table becomes absurdly large. */
    if (table_size >= 1073741824)
    {
        printf("Hash table size limit reached.\n");
        return 0;
    }

    /* Step 2: doubling. "*=" means "multiply and store back". */
    table_size *= 2;

    /* Step 3: calloc asks the computer for memory and FILLS IT WITH ZEROS,
       so every new slot starts with used = 0 (empty).
       It returns NULL if the computer has no memory left. */
    new_table = calloc(
        (size_t)table_size,
        sizeof(struct HashEntry)      /* size of ONE slot, in bytes        */
    );

    /* Step 4: allocation failed, so undo the doubling and give up. */
    if (new_table == NULL)
    {
        table_size = old_size;

        printf("Error increasing hash table size.\n");

        return 0;
    }

    /* The rest of the program will use the new table. */
    table = new_table;

    /* Step 5: copy each used entry to its new slot.
       The slot numbers change because table_size changed, so we ask
       find_slot() for the new position of each key. */
    for (i = 0; i < old_size; i++)
    {
        if (old_table[i].used == 1)
        {
            int slot = find_slot(old_table[i].key);

            /* Structs can be copied with a single '=' in C. */
            table[slot] = old_table[i];
        }
    }

    /* Step 6: give the old memory back to the computer. */
    free(old_table);

    return 1;
}


/* ========================================================================
   FUNCTION 5: ensure_occurrence_capacity
   Makes sure the occurrences array has room for one more item.
   ======================================================================== */

/* Grow occurrence storage only when additional space is required.
   realloc() resizes a block of memory and keeps the old content.
   We start with room for 1024 occurrences and double whenever we run out.
*/

/*
PSEUDOCODE - OCCURRENCE STORAGE
1. Check whether the occurrence array has free space.
2. If space is available, continue.
3. Otherwise choose a larger capacity (initially 1024, then double).
4. Reallocate memory.
5. If reallocation fails, report failure.
6. Update the array pointer and capacity.
*/
static int ensure_occurrence_capacity(void)
{
    size_t new_capacity;                 /* size we want to ask for          */
    struct Occurrence *temp;             /* temporary pointer, see Step 4    */

    /* Step 1-2: if the array is not yet full, nothing to do. */
    if ((size_t)occurrence_count < occurrence_capacity)
        return 1;

    /* Step 3: choose the new size. */
    if (occurrence_capacity == 0)
        new_capacity = 1024;             /* first time: start with 1024      */
    else
    {
        /* Guard against overflow: doubling a huge number could break int. */
        if (occurrence_capacity > (size_t)INT_MAX / 2)
        {
            printf("Occurrence storage limit reached.\n");
            return 0;
        }
        new_capacity = occurrence_capacity * 2;   /* otherwise double it     */
    }

    /* Never ask for more than an int can index. */
    if (new_capacity > (size_t)INT_MAX)
        new_capacity = (size_t)INT_MAX;

    /* Step 4: ask for the new memory. We use a temporary pointer so that
       if realloc fails, we do not lose the old array. */
    temp = realloc(occurrences, new_capacity * sizeof(*occurrences));

    /* Step 5: check for failure. */
    if (temp == NULL)
    {
        printf("Unable to allocate memory for k-mer occurrences.\n");
        return 0;
    }

    /* Step 6: save the new pointer and capacity. */
    occurrences = temp;
    occurrence_capacity = new_capacity;
    return 1;
}


/* ========================================================================
   FUNCTION 6: add_kmer
   Records one k-mer occurrence in the hash table.
   ======================================================================== */

/* Add a k-mer and its position to the hash table. */

/*
PSEUDOCODE - ADD A K-MER TO THE HASH TABLE
1. Find the slot for the encoded K-mer key.
2. If the key is new:
   a. Check whether adding it would exceed 70% load.
   b. If needed, resize the table and find the slot again.
   c. Initialize a new hash entry and increase the distinct K-mer count.
3. Ensure that occurrence storage has enough capacity.
4. Store the FASTA record number and sequence position.
5. Link this occurrence to the K-mer's occurrence list.
6. Increase the K-mer occurrence count.
7. Return success.
*/
int add_kmer(unsigned long long key,
             int record_number,
             int position)
{
    int slot;                    /* where this key lives in the table        */
    int new_occurrence;          /* index of the occurrence we are adding    */

    /* Step 1: find where this key is (or should go). */
    slot = find_slot(key);

    /* Step 2: is this a k-mer we have never seen before? */
    if (table[slot].used == 0)
    {
        /* 2a and 2b: if the table would be more than 70% full after adding
           this key, make it bigger first. The multiplications by 10 and 7
           avoid decimal numbers: (n+1)*10 > size*7 means load > 70%.     */
        if ((unique_kmers + 1) * 10 > table_size * 7)
        {
            if (!resize_table())
                return 0;

            /* The table has changed, so the old slot number is invalid. */
            slot = find_slot(key);
        }

        /* 2c: set up the new entry. */
        table[slot].used = 1;            /* mark slot as occupied           */
        table[slot].key = key;

        table[slot].first = -1;          /* no occurrences yet              */
        table[slot].last = -1;
        table[slot].count = 0;

        unique_kmers++;                  /* one more distinct k-mer         */
    }

    /* Step 3: make sure the big occurrence array has space. */
    if (!ensure_occurrence_capacity())
        return 0;

    /* Step 4: store the new occurrence.
       occurrence_count++ gives the current value AND then adds 1,
       so new_occurrence is the index of the new item. */
    new_occurrence = occurrence_count++;

    /* "a.b" selects field b from struct a. "a->b" is the same for pointers.
       Here occurrences[...] is a struct, so we use '.'. */
    occurrences[new_occurrence].record_number =
        record_number;

    occurrences[new_occurrence].position =
        position;

    occurrences[new_occurrence].next = -1;   /* this is currently the last   */

    /* Step 5: link the occurrence into the chain for this k-mer. */

    /* If this is the first occurrence, it is both first and last. */
    if (table[slot].first == -1)
    {
        table[slot].first = new_occurrence;
        table[slot].last = new_occurrence;
    }

    /* Otherwise, the previous last occurrence now points to this one,
       and this one becomes the new last. */
    else
    {
        occurrences[table[slot].last].next =
            new_occurrence;

        table[slot].last = new_occurrence;
    }

    /* Step 6: count one more occurrence of this k-mer. */
    table[slot].count++;

    /* Step 7: success. */
    return 1;
}


/* ========================================================================
   FUNCTION 7: build_lookup_table
   Slides a window of length k along every sequence and indexes each window.
   ======================================================================== */

/* Build lookup table using all FASTA records.

   A "sliding window" moves one base at a time:
     sequence "ACGTA", k = 3  -> windows: ACG (pos 0), CGT (pos 1), GTA (pos 2)
*/

/*
PSEUDOCODE - BUILD THE K-MER LOOKUP TABLE
1. Visit each FASTA record.
2. Slide a window of length k across its DNA sequence.
3. Encode each window into a two-bit K-mer key.
4. Skip windows containing invalid DNA bases.
5. Add each valid key, record number, and position to the hash table.
6. Stop and report failure if insertion fails.
7. Return success after all records have been processed.
*/
int build_lookup_table(int record_count)
{
    int record;                  /* which FASTA record we are on             */
    int position;                /* where the window starts in that record   */

    /* Step 1: loop over all records (0 .. record_count - 1). */
    for (record = 0; record < record_count; record++)
    {
        /* Length of this record's DNA. */
        int length = (int)strlen(sequence[record]);

        /* Step 2: the window starts at position 0, 1, 2, ...
           The last valid start is length - k, because the window needs
           k letters to fit. */
        for (position = 0;
             position <= length - k;
             position++)
        {
            unsigned long long key;   /* will receive the encoded window    */

            /* Steps 3 and 4: encode the window. encode_dna returns 0 if the
               window contains a non-ACGT letter, and then we skip it. */
            if (encode_dna(
                    sequence[record] + position,  /* start of the window     */
                    k,                            /* how many letters        */
                    &key))                        /* '&' = address of key    */
            {
                /* Step 5 and 6: store it. Stop if the insert failed. */
                if (!add_kmer(key, record, position))
                    return 0;
            }
        }
    }

    /* Step 7 */
    return 1;
}


/* ========================================================================
   FUNCTION 8: write_kmer_results
   Writes kmer_results.txt: one row per k-mer per record it appears in.
   ======================================================================== */

/* Write every k-mer found in each reference to kmer_results.txt. */

/*
PSEUDOCODE - WRITE K-MER RESULTS
1. Open kmer_results.txt and write the column headings.
2. Visit every occupied hash-table entry.
3. For each FASTA record, count occurrences of that K-mer.
4. If the K-mer occurs in the record:
   a. Recover its sequence from the first occurrence position.
   b. Write the accession/header, K-mer, decimal key, and count.
   c. Write all occurrence positions.
5. Close the output file and report success.
*/
int write_kmer_results(int record_count)
{
    FILE *fp;                    /* handle to the output file                */
    int i, record, j;            /* loop counters                            */
    int index;                   /* walks along the occurrence chain         */
    int count;                   /* occurrences of this k-mer in one record  */
    int first_position;          /* position of its first occurrence         */
    char kmer[33];               /* room for up to 32 letters plus '\0'      */

    /* Step 1: open the file for writing ("w" erases any old version). */
    fp = fopen("kmer_results.txt", "w");

    if (fp == NULL)
    {
        printf("Error creating result file.\n");
        return 0;
    }

    /* Column headings. "\t" is a TAB character, so the file opens nicely
       in a spreadsheet. */
    fprintf(fp, "Accession_No\tKmer\tDecimal_Key\tCount\tPositions\n");

    /* Step 2: visit every slot of the hash table. */
    for (i = 0; i < table_size; i++)
    {
        /* Skip empty slots. */
        if (table[i].used == 1)
        {
            /* Step 3: for this k-mer, check each record separately. */
            for (record = 0; record < record_count; record++)
            {
                count = 0;
                first_position = -1;

                /* First pass: walk the chain of occurrences and count
                   how many belong to this record. */
                index = table[i].first;

                while (index != -1)
                {
                    if (occurrences[index].record_number == record)
                    {
                        count++;

                        /* Remember the first position we see for this record. */
                        if (first_position == -1)
                            first_position = occurrences[index].position;
                    }

                    /* Move to the next occurrence in the chain. */
                    index = occurrences[index].next;
                }

                /* Step 4: only write rows where the k-mer really occurs. */
                if (count > 0)
                {
                    /* 4a: copy the k-mer letters from the sequence. strncpy
                       copies at most k characters. We then add '\0' so C
                       knows where the string ends. */
                    strncpy(kmer,
                            sequence[record] + first_position, k);

                    kmer[k] = '\0';

                    /* 4b: write accession, k-mer, key and count.
                       %llu = unsigned long long, %d = int, %s = string. */
                    fprintf(fp, "%s\t%s\t%llu\t%d\t",
                            header[record], kmer, table[i].key, count);

                    /* 4c: second pass: write each position, separated by
                       commas. j counts how many we have written so far. */
                    index = table[i].first;
                    j = 0;

                    while (index != -1)
                    {
                        if (occurrences[index].record_number == record)
                        {
                            /* Put a comma BEFORE every position except the first. */
                            if (j > 0)
                                fprintf(fp, ", ");

                            fprintf(fp, "%d",
                                    occurrences[index].position);

                            j++;
                        }

                        index = occurrences[index].next;
                    }

                    /* End this row. */
                    fprintf(fp, "\n");
                }
            }
        }
    }

    /* Step 5: close the file and report. */
    fclose(fp);

    printf("\nK-mer results saved in kmer_results.txt\n");

    return 1;
}


/* ========================================================================
   FUNCTION 9: motif_matches_at
   Checks whether the full motif appears at one position of one record.
   ======================================================================== */

/* Check whether the full motif matches sequence[record] at position.
   'static' = only used inside this file.
   The index check is needed because a window of length k can be at the
   very end of the sequence, and a longer motif might not fit there. */

/*
PSEUDOCODE - VERIFY A COMPLETE MOTIF
1. Check that the motif fits within the DNA sequence.
2. Compare each motif base with the corresponding sequence base.
3. If any base differs, return no match.
4. If all bases match, return a match.
*/
static int motif_matches_at(int record, int position,
                            const char *motif, int motif_length)
{
    int i;                                             /* loop counter       */
    int length = (int)strlen(sequence[record]);        /* length of sequence */

    /* Step 1: if the motif would run past the end, it cannot match. */
    if (position + motif_length > length)
        return 0;

    /* Steps 2 and 3: compare letter by letter. */
    for (i = 0; i < motif_length; i++)
    {
        if (toupper((unsigned char)sequence[record][position + i]) !=
            toupper((unsigned char)motif[i]))
            return 0;                    /* one mismatch is enough to fail */
    }

    /* Step 4: no mismatch was found, so it matches. */
    return 1;
}


/* ========================================================================
   FUNCTION 10: write_motif_table
   Searches ONE motif (both strands) and appends results to motif_table.txt.
   ======================================================================== */

/*
 * DNA has two strands, and they run in opposite directions. Reading the
 * opposite strand backwards gives the REVERSE COMPLEMENT:
 *   1. Reverse the letters.
 *   2. Replace each base by its partner: A<->T, C<->G.
 * Example: motif "GATT" -> reverse "TTAG" -> complement "AATC".
 * So we search for both "GATT" (+ strand) and "AATC" (- strand).
 *
 * Columns: Query_Motif, Matched_Sequence, Strand, Accession_No,
 *          Sequence_Length, Count, Positions.
 */

/*
PSEUDOCODE - VALIDATE AND SEARCH A MOTIF
1. Check that motif length is at least k and fits the buffer.
2. Convert the motif to uppercase and validate A, C, G, and T.
3. Generate the reverse complement.
4. Open motif_table.txt in append mode; write headings if needed.
5. Search the forward motif and reverse-complement pattern.
6. Avoid searching the reverse pattern twice if it is a palindrome.
7. Encode the first k bases and find their hash-table slot.
8. For each candidate occurrence, verify the complete motif.
9. Count matches and collect their positions for each FASTA record.
10. Write the query, matched pattern, strand, accession, sequence length,
    count, and positions to the output file.
11. Close the file and return success.
*/
int write_motif_table(const char *motif, int record_count)
{
    FILE *fp;                              /* handle to motif_table.txt       */
    int motif_length = (int)strlen(motif); /* how many letters the motif has  */
    char normalized[1000];                 /* upper-case copy of the motif    */
    char reverse_complement[1000];         /* the opposite strand             */
    int i;                                 /* loop counter                    */
    long file_size;                        /* used to check if file is empty  */

    /* Step 1: the motif must be at least k letters, and must fit in our
       buffers (1000 characters including the final '\0'). */
    if (motif_length < k || motif_length >= (int)sizeof(normalized))
        return 0;

    /* Step 2: copy each letter in upper case, and reject anything that is
       not A, C, G or T. */
    for (i = 0; i < motif_length; i++)
    {
        char base = (char)toupper((unsigned char)motif[i]);
        if (base != 'A' && base != 'C' && base != 'G' && base != 'T')
            return 0;
        normalized[i] = base;
    }
    normalized[motif_length] = '\0';       /* end-of-string marker            */

    /* Step 3: reverse complement. We read the motif from its LAST letter
       backwards, and swap each letter for its partner:
         A -> T,  T -> A,  C -> G,  G -> C.
       The nested '?:' expressions are a short form of if/else. */
    for (i = 0; i < motif_length; i++)
    {
        char base = normalized[motif_length - 1 - i];
        reverse_complement[i] = (base == 'A') ? 'T' :
                                (base == 'T') ? 'A' :
                                (base == 'C') ? 'G' : 'C';
    }
    reverse_complement[motif_length] = '\0';

    /* Step 4: open in "a+" mode = append (add to the end), and allow reading.
       Appending means results for several motifs stack up in one file. */
    fp = fopen("motif_table.txt", "a+");
    if (fp == NULL)
    {
        printf("Error opening motif_table.txt.\n");
        return 0;
    }

    /* Move to the end of the file and ask how big it is. Zero bytes means
       the file is empty, so we need to write the column headings first. */
    fseek(fp, 0, SEEK_END);
    file_size = ftell(fp);
    if (file_size == 0)
        fprintf(fp, "Query_Motif\tMatched_Sequence\tStrand\tAccession_No\tSequence_Length\tCount\tPositions\n");

    /* Step 5: search the forward motif and then the reverse complement.
       Two parallel arrays: patterns[] holds the sequence to look for,
       strands[] holds the matching label "+" or "-". */
    {
        const char *patterns[2] = { normalized, reverse_complement };
        const char *strands[2] = { "+", "-" };
        int pass;                          /* 0 = forward, 1 = reverse       */

        for (pass = 0; pass < 2; pass++)
        {
            unsigned long long key;        /* encoded first k bases           */
            int slot, record;

            /* Step 6: if the motif equals its own reverse complement (a
               "palindrome"), the reverse search would find the same hits.
               'continue' skips the rest of this loop and goes to the next pass. */
            if (pass == 1 && strcmp(normalized, reverse_complement) == 0)
                continue;

            /* Step 7: encode the first k bases of the pattern as a key and
               find that key's slot. The key is the index we search by. */
            if (!encode_dna(patterns[pass], k, &key))
                continue;

            slot = find_slot(key);

            /* No such k-mer anywhere in the data: nothing to report. */
            if (table[slot].used != 1)
                continue;

            /* Step 8 and 9: for each FASTA record, count the real matches. */
            for (record = 0; record < record_count; record++)
            {
                int occurrence = table[slot].first;   /* start of chain     */
                int count = 0;
                int printed = 0;

                /* Walk the chain. Each candidate starts with the same k bases,
                   so we must check the rest of the motif with motif_matches_at. */
                while (occurrence != -1)
                {
                    if (occurrences[occurrence].record_number == record &&
                        motif_matches_at(record, occurrences[occurrence].position,
                                         patterns[pass], motif_length))
                        count++;
                    occurrence = occurrences[occurrence].next;
                }

                /* This record has no real match: skip it. */
                if (count == 0)
                    continue;

                /* Step 10: write the row. First build the accession: the
                   header text up to the first space. For example:
                   ">NZ_ABC.1 Some organism" -> "NZ_ABC.1". */
                {
                    char accession[HEADER_SIZE];
                    const char *h = header[record];
                    int a = 0;
                    /* Copy characters until a space or the end of the header. */
                    while (*h && !isspace((unsigned char)*h) && a < HEADER_SIZE - 1)
                        accession[a++] = *h++;   /* copy, then move both on  */
                    accession[a] = '\0';

                    fprintf(fp, "%s\t%s\t%s\t%s\t%d\t%d\t",
                            normalized, patterns[pass], strands[pass], accession,
                            (int)strlen(sequence[record]), count);
                }

                /* Second walk: print each matching position, comma separated.
                   'printed++ > 0' prints a comma only after the first item. */
                occurrence = table[slot].first;
                while (occurrence != -1)
                {
                    if (occurrences[occurrence].record_number == record &&
                        motif_matches_at(record, occurrences[occurrence].position,
                                         patterns[pass], motif_length))
                    {
                        if (printed++ > 0)
                            fprintf(fp, ",");
                        fprintf(fp, "%d", occurrences[occurrence].position);
                    }
                    occurrence = occurrences[occurrence].next;
                }
                fprintf(fp, "\n");        /* end of this row */
            }
        }
    }

    /* Step 11: close the file and report success. */
    fclose(fp);
    return 1;
}


/* ========================================================================
   FUNCTION 11: run_motif_search   (the workflow "manager")
   Ties all the other functions together, and talks to the user.
   ======================================================================== */

/* Main function of the hash module. It calls the other functions in order. */

/*
PSEUDOCODE - RUN THE COMPLETE MOTIF-SEARCH WORKFLOW
1. Ask the user for k and validate that it is between 1 and 32.
2. Reset hash-table and occurrence counters.
3. Allocate the initial hash table.
4. Build the lookup table from all FASTA records.
5. Initialize motif_table.txt with its column headings.
6. Write the indexed K-mer information to kmer_results.txt.
7. Repeatedly ask the user for a motif.
8. If the user enters EXIT, stop accepting motifs.
9. Otherwise validate and search the motif and its reverse complement.
10. Append valid search results to motif_table.txt.
11. Free allocated memory.
12. Display completion and return success.
*/
int run_motif_search(int record_count)
{
    char motif[1000];                 /* buffer for one motif typed by user */

    /* Step 1: ask for k. scanf reads input. "&k" gives scanf the address
       of k so it can store the typed number there.
       scanf returns how many values it read; we need exactly 1. */
    printf("\nEnter k (between 1 and 32): ");

    if (scanf("%d", &k) != 1 || k < 1 || k > 32)
    {
        printf("Invalid k. Enter a number from 1 to 32.\n");
        return 0;
    }

    /* Step 2: reset the counters so a repeated run starts clean. */
    table_size = INITIAL_TABLE_SIZE;
    unique_kmers = 0;
    occurrence_count = 0;

    /* Step 3: create the initial hash table with all slots set to zero. */
    table = calloc(
        (size_t)table_size,
        sizeof(struct HashEntry)
    );

    if (table == NULL)
    {
        printf("Error creating hash table.\n");
        return 0;
    }

    /* Step 4: index every k-mer from every record. */
    printf("\nBuilding lookup table...\n");

    if (!build_lookup_table(record_count))
    {
        /* On failure, free everything we created and reset the pointers
           to NULL so no memory is used or leaked. */
        free(table);
        table = NULL;
        free(occurrences);
        occurrences = NULL;
        occurrence_capacity = 0;
        return 0;
    }

    printf("\nLookup table created successfully.\n");

    printf("Different k-mers: %d\n", unique_kmers);

    printf("Total k-mer occurrences: %d\n",
           occurrence_count);

    printf("Hash table size: %d\n", table_size);

    /* Step 5: create motif_table.txt fresh ("w" erases old content) and
       write its column headings. Each run starts with an empty results file. */
    {
        FILE *motif_fp = fopen("motif_table.txt", "w");
        if (motif_fp == NULL)
        {
            free(table);
            table = NULL;
            free(occurrences);
            occurrences = NULL;
            occurrence_capacity = 0;
            return 0;
        }
        fprintf(motif_fp, "Query_Motif\tMatched_Sequence\tStrand\tAccession_No\tSequence_Length\tCount\tPositions\n");
        fclose(motif_fp);
    }

    /* Step 6: write the k-mer report file. */
    if (!write_kmer_results(record_count))
    {
        free(table);
        table = NULL;
        free(occurrences);
        occurrences = NULL;
        occurrence_capacity = 0;
        return 0;
    }

    /* Steps 7 to 10: keep asking for motifs until the user types EXIT. */
    while (1)                      /* 'while (1)' = loop forever; use break to stop */
    {
        printf("\nEnter a motif to search (or EXIT to stop): ");

        /* scanf("%999s") reads one word (no spaces), at most 999 letters. */
        if (scanf("%999s", motif) != 1)
            break;                 /* input ended or failed, so stop */

        /* Step 8: the user typed EXIT (upper or lower case). */
        if (strcmp(motif, "EXIT") == 0 ||
            strcmp(motif, "exit") == 0)
            break;

        /* Step 9 and 10: search it. If the function returns 0 the motif
           was invalid. Otherwise results were appended to the file. */
        if (!write_motif_table(motif, record_count))
            printf("Invalid motif or error writing motif results. Use A, C, G, T and length >= k.\n");
        else
            printf("Motif results appended to motif_table.txt.\n");
    }

    /* Step 11: free all the memory we used, and reset the pointers. */
    free(table);
    table = NULL;
    free(occurrences);
    occurrences = NULL;
    occurrence_capacity = 0;

    printf("\nMotif search completed.\n");

    /* Step 12 */
    return 1;
}

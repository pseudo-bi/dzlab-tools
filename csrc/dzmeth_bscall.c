/*
 * dzmeth-bscall - fast core of the dzmeth bisulfite pipeline (single-end reads).
 *
 *   dzmeth-bscall prepare --chunks N (--out-prefix P | --select K) READS.fastq[.gz]...
 *       --select K writes only chunk K (reads K, K+N, K+2N, ...) to standard
 *       output or to each file descriptor given with --fd (repeatable), so
 *       that bowtie processes can read it from pipes.
 *       Writes P.<k>.fa (k = 0..N-1): reads in FASTA form with C->T conversion,
 *       distributed round-robin (read i goes to chunk i mod N).  Read names are the
 *       first token of the FASTQ header, as in fq_all2std.pl fq2fa.
 *
 *   dzmeth-bscall call --reference REF.fa --chunks N --left P --right Q
 *                      --read-size 76 --left-splice 1 45 --right-splice 46 76
 *                      [--max-hits 10] [--library-size 0] [--trust-dash-2] [--legacy]
 *                      [--sites FILE|-] [--summary FILE] READS.fastq[.gz]...
 *       Reads the bowtie outputs P.<k>.out (left fragment) and Q.<k>.out (right
 *       fragment) in original read order, decides which fragments are kept exactly
 *       as parse_bowtie.pl + correlatePairedEnds.pl (single ends) do, and counts
 *       C (methylated) and T (unmethylated) calls per reference cytosine, as
 *       countMethylation.pl does.  Writes one line per cytosine with c + t > 0:
 *           chrom  pos  strand  context  c  t      (1-based, sorted, header line)
 *
 *       --legacy reproduces two historical errors of the original tools:
 *         - the last base of every fragment is not examined (countMethylation.pl);
 *         - a resolved R/U pair puts the right fragment on the opposite strand
 *           (correlatePairedEnds.pl, paired-end logic applied to single ends).
 *       Without --legacy both are corrected, as in the patched Perl tools.
 *
 * Plain C99 + zlib.  Build: make -C csrc
 */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <zlib.h>

#define MAXHITS 1024
#define LINEBUF (1 << 16)

static void die(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "dzmeth-bscall: ");
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    va_end(ap);
    exit(1);
}

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory (%zu bytes)", n);
    return p;
}

static void *xcalloc(size_t n, size_t s) {
    void *p = calloc(n ? n : 1, s);
    if (!p) die("out of memory (%zu bytes)", n * s);
    return p;
}

static char *xstrdup(const char *s) {
    size_t n = strlen(s) + 1;
    char *p = xmalloc(n);
    memcpy(p, s, n);
    return p;
}

/* ------------------------------------------------------------------------ */
/* line reader over a sequence of (optionally gzipped) files                  */

typedef struct {
    char **files;
    int nfiles, cur;
    gzFile gz;
    char *buf;
    long lineno;
} reader_t;

static void reader_open(reader_t *r, char **files, int n) {
    memset(r, 0, sizeof *r);
    r->files = files;
    r->nfiles = n;
    r->cur = -1;
    r->buf = xmalloc(LINEBUF);
}

/* Returns pointer to the line without trailing \r\n, or NULL at end of input. */
static char *reader_line(reader_t *r) {
    for (;;) {
        if (!r->gz) {
            if (++r->cur >= r->nfiles) return NULL;
            r->gz = gzopen(r->files[r->cur], "rb");
            if (!r->gz) die("cannot open %s: %s", r->files[r->cur], strerror(errno));
            gzbuffer(r->gz, 1 << 20);
            r->lineno = 0;
        }
        if (gzgets(r->gz, r->buf, LINEBUF)) {
            size_t n = strlen(r->buf);
            if (n == LINEBUF - 1 && r->buf[n - 1] != '\n')
                die("%s:%ld: line too long", r->files[r->cur], r->lineno + 1);
            while (n && (r->buf[n - 1] == '\n' || r->buf[n - 1] == '\r')) r->buf[--n] = 0;
            r->lineno++;
            return r->buf;
        }
        int err;
        const char *msg = gzerror(r->gz, &err);
        if (err != Z_OK && err != Z_STREAM_END) die("%s: read error: %s", r->files[r->cur], msg);
        gzclose(r->gz);
        r->gz = NULL;
        if (r->cur + 1 >= r->nfiles) return NULL;     /* keep position of the last file */
    }
}

static const char *reader_where(reader_t *r) {
    static char where[4096];
    int k = r->cur < r->nfiles ? r->cur : r->nfiles - 1;     /* at EOF: the last file */
    snprintf(where, sizeof where, "%s:%ld", k >= 0 ? r->files[k] : "?", r->lineno);
    return where;
}

/* FASTQ record: name (first token after '@') and sequence. */
typedef struct {
    char name[4096];
    char seq[LINEBUF];
    size_t seqlen;
} fqrec_t;

static int fastq_next(reader_t *r, fqrec_t *q) {
    char *h = reader_line(r);
    if (!h) return 0;
    if (h[0] != '@') die("%s: malformed FASTQ: header does not start with '@'", reader_where(r));
    size_t k = 0;
    for (const char *p = h + 1; *p && !isspace((unsigned char)*p) && k < sizeof q->name - 1; p++) q->name[k++] = *p;
    q->name[k] = 0;
    if (!k) die("%s: malformed FASTQ: empty read name", reader_where(r));
    char *s = reader_line(r);
    if (!s) die("%s: malformed FASTQ: truncated record", reader_where(r));
    q->seqlen = strlen(s);
    memcpy(q->seq, s, q->seqlen + 1);
    char *plus = reader_line(r);
    if (!plus) die("%s: malformed FASTQ: truncated record", reader_where(r));
    if (plus[0] != '+') die("%s: malformed FASTQ: missing '+' line", reader_where(r));
    char *qual = reader_line(r);
    if (!qual) die("%s: malformed FASTQ: truncated record", reader_where(r));
    if (strlen(qual) != q->seqlen) die("%s: malformed FASTQ: quality length differs from sequence length", reader_where(r));
    return 1;
}

/* ------------------------------------------------------------------------ */
/* prepare                                                                    */

static void write_fasta(FILE *f, const fqrec_t *q) {
    fputc('>', f);
    fputs(q->name, f);
    fputc('\n', f);
    fwrite(q->seq, 1, q->seqlen, f);
    fputc('\n', f);
}

static int cmd_prepare(int argc, char **argv) {
    int nchunks = 0, select = -1, fds[8], nfds = 0;
    long read_size = 0;     /* 0: do not check read lengths */
    const char *prefix = NULL;
    int i = 0;
    for (; i < argc; i++) {
        if (!strcmp(argv[i], "--chunks") && i + 1 < argc) nchunks = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--out-prefix") && i + 1 < argc) prefix = argv[++i];
        else if (!strcmp(argv[i], "--select") && i + 1 < argc) select = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--read-size") && i + 1 < argc) read_size = atol(argv[++i]);
        else if (!strcmp(argv[i], "--fd") && i + 1 < argc) {
            if (nfds == 8) die("prepare: at most 8 --fd");
            fds[nfds++] = atoi(argv[++i]);
        }
        else if (argv[i][0] == '-' && argv[i][1] == '-') die("prepare: unknown option %s", argv[i]);
        else break;
    }
    if (nchunks < 1 || !prefix == (select < 0) || i >= argc || select >= nchunks)
        die("usage: prepare --chunks N (--out-prefix P | --select K) READS...");
    FILE **out = xmalloc(sizeof(FILE *) * nchunks);
    for (int k = 0; k < nchunks; k++) {
        if (select >= 0) {
            out[k] = NULL;
            continue;
        }
        char path[4096];
        snprintf(path, sizeof path, "%s.%d.fa", prefix, k);
        out[k] = fopen(path, "w");
        if (!out[k]) die("cannot write %s: %s", path, strerror(errno));
        setvbuf(out[k], NULL, _IOFBF, 1 << 20);
    }
    FILE *sel[8];
    int nsel = 0;
    if (select >= 0) {
        if (nfds == 0) sel[nsel++] = stdout;
        for (int k = 0; k < nfds; k++) {
            sel[nsel] = fdopen(fds[k], "w");
            if (!sel[nsel]) die("cannot write to fd %d: %s", fds[k], strerror(errno));
            nsel++;
        }
        for (int k = 0; k < nsel; k++) setvbuf(sel[k], NULL, _IOFBF, 1 << 20);
    } else if (nfds) {
        die("prepare: --fd requires --select");
    }
    reader_t r;
    reader_open(&r, argv + i, argc - i);
    fqrec_t *q = xmalloc(sizeof *q);
    uint64_t n = 0;
    while (fastq_next(&r, q)) {
        int k = (int)(n % (uint64_t)nchunks);
        n++;
        if (read_size && (long)q->seqlen != read_size)
            die("read %s has %zu bases but --read-size is %ld; all reads must have exactly the same length "
                "(trim or filter them first, or set --read-size and the splices to match)",
                q->name, q->seqlen, read_size);
        if (select >= 0 && k != select) continue;
        /* convert.pl c2t: lines that start with [ACGTN] (any case) are converted */
        if (strchr("ACGTNacgtn", q->seq[0]) && q->seq[0])
            for (size_t j = 0; j < q->seqlen; j++) {
                if (q->seq[j] == 'C') q->seq[j] = 'T';
                else if (q->seq[j] == 'c') q->seq[j] = 't';
            }
        if (select >= 0)
            for (int j = 0; j < nsel; j++) write_fasta(sel[j], q);
        else
            write_fasta(out[k], q);
    }
    for (int k = 0; k < nchunks; k++)
        if (out[k] && fclose(out[k])) die("write error: %s", strerror(errno));
    for (int k = 0; k < nsel; k++)
        if (fclose(sel[k])) die("write error: %s", strerror(errno));
    if (select < 0) printf("reads\t%" PRIu64 "\n", n);
    else fprintf(stderr, "reads\t%" PRIu64 "\n", n);
    return 0;
}

/* ------------------------------------------------------------------------ */
/* reference                                                                  */

typedef struct {
    char *name;     /* first token of the FASTA header */
    char *lname;    /* lower-cased (the original tools look sequences up this way) */
    char *seq;
    int64_t len;
    uint32_t *c, *t;
} chrom_t;

typedef struct {
    chrom_t *v;
    int n, cap;
    /* hash: lower-cased name -> index */
    int *slots;
    int nslots;
} genome_t;

static uint64_t fnv1a(const char *s) {
    uint64_t h = 1469598103934665603ULL;
    for (; *s; s++) h = (h ^ (unsigned char)*s) * 1099511628211ULL;
    return h;
}

static int genome_find(const genome_t *g, const char *lname) {
    uint64_t h = fnv1a(lname);
    for (int k = 0; k < g->nslots; k++) {
        int s = g->slots[(h + k) % g->nslots];
        if (s < 0) return -1;
        if (!strcmp(g->v[s].lname, lname)) return s;
    }
    return -1;
}

static void genome_load(genome_t *g, const char *path) {
    memset(g, 0, sizeof *g);
    char *files[1] = {(char *)path};
    reader_t r;
    reader_open(&r, files, 1);
    char *line;
    size_t cap = 0, len = 0;
    char *seq = NULL;
    while ((line = reader_line(&r))) {
        if (line[0] == '>') {
            if (g->n) { g->v[g->n - 1].seq = seq; g->v[g->n - 1].len = (int64_t)len; }
            if (g->n == g->cap) {
                g->cap = g->cap ? 2 * g->cap : 16;
                g->v = realloc(g->v, sizeof(chrom_t) * g->cap);
                if (!g->v) die("out of memory");
            }
            chrom_t *c = &g->v[g->n++];
            memset(c, 0, sizeof *c);
            char *p = line + 1;
            size_t k = 0;
            while (p[k] && !isspace((unsigned char)p[k])) k++;
            c->name = xmalloc(k + 1);
            memcpy(c->name, p, k);
            c->name[k] = 0;
            c->lname = xstrdup(c->name);
            for (char *q = c->lname; *q; q++) *q = (char)tolower((unsigned char)*q);
            cap = 1 << 20;
            len = 0;
            seq = xmalloc(cap);
        } else {
            if (!g->n) die("%s: sequence before first FASTA header", path);
            size_t n = strlen(line);
            if (len + n + 1 > cap) {
                while (len + n + 1 > cap) cap *= 2;
                seq = realloc(seq, cap);
                if (!seq) die("out of memory");
            }
            memcpy(seq + len, line, n);
            len += n;
            seq[len] = 0;
        }
    }
    if (!g->n) die("%s: no sequences", path);
    g->v[g->n - 1].seq = seq;
    g->v[g->n - 1].len = (int64_t)len;
    g->nslots = 4 * g->n + 7;
    g->slots = xmalloc(sizeof(int) * g->nslots);
    for (int k = 0; k < g->nslots; k++) g->slots[k] = -1;
    for (int i = 0; i < g->n; i++) {
        if (genome_find(g, g->v[i].lname) >= 0) die("%s: duplicate sequence name %s", path, g->v[i].name);
        uint64_t h = fnv1a(g->v[i].lname);
        int k = 0;
        while (g->slots[(h + k) % g->nslots] >= 0) k++;
        g->slots[(h + k) % g->nslots] = i;
        g->v[i].c = xcalloc((size_t)g->v[i].len + 2, sizeof(uint32_t));
        g->v[i].t = xcalloc((size_t)g->v[i].len + 2, sizeof(uint32_t));
    }
}

/* ------------------------------------------------------------------------ */
/* bowtie hits                                                                */

typedef struct {
    char ref[256];  /* bowtie reference name, e.g. chr1 or RC_chr1 */
    int64_t coord;  /* 1-based (bowtie -B 1) */
    int mm;         /* number of mismatches */
} hit_t;

typedef struct {
    hit_t h[MAXHITS];
    int n;          /* number of usable hits after the max-hits rule (0 = NM) */
    int nraw;
    int rank[4];
} hits_t;

typedef struct {
    gzFile gz;
    char path[4096];
    char line[LINEBUF];
    int have;
    long lineno;
} chunk_t;

static void chunk_advance(chunk_t *c) {
    if (gzgets(c->gz, c->line, LINEBUF)) {
        size_t n = strlen(c->line);
        while (n && (c->line[n - 1] == '\n' || c->line[n - 1] == '\r')) c->line[--n] = 0;
        c->have = 1;
        c->lineno++;
    } else {
        c->have = 0;
    }
}

/* Collect the bowtie lines of read `name` from chunk `c` (they are contiguous). */
static void collect_hits(chunk_t *c, const char *name, hits_t *hs, int max_hits) {
    hs->n = hs->nraw = 0;
    memset(hs->rank, 0, sizeof hs->rank);
    size_t nl = strlen(name);
    while (c->have && !strncmp(c->line, name, nl) && c->line[nl] == '\t') {
        /* name strand ref offset seq qual alternatives mismatches, or with
         * bowtie --suppress 5,6,7: name strand ref offset mismatches */
        char *f[8] = {0};
        int nf = 0;
        char *p = c->line;
        f[nf++] = p;
        while (*p && nf < 8) {
            if (*p == '\t') { *p = 0; f[nf++] = p + 1; }
            p++;
        }
        if (nf < 4 || nf == 6) die("%s:%ld: malformed bowtie line", c->path, c->lineno);
        const char *mmf = nf >= 7 ? f[7] : f[4];       /* NULL if absent */
        if (strcmp(f[1], "+")) die("%s:%ld: unexpected strand '%s' (bowtie must run with --norc)", c->path, c->lineno, f[1]);
        if (hs->nraw == MAXHITS) die("%s: more than %d hits for read %s", c->path, MAXHITS, name);
        hit_t *h = &hs->h[hs->nraw++];
        if (strlen(f[2]) >= sizeof h->ref) die("%s:%ld: reference name too long", c->path, c->lineno);
        strcpy(h->ref, f[2]);
        h->coord = strtoll(f[3], NULL, 10);
        int mm = 0;
        if (mmf && mmf[0]) {
            mm = 1;
            for (const char *q = mmf; *q; q++) mm += *q == ',';
        }
        h->mm = mm;
        if (mm < 4) hs->rank[mm]++;
        chunk_advance(c);
    }
    hs->n = hs->nraw;
    if (hs->nraw > 1) {
        /* correlatePairedEnds.pl sorts by the mismatch digit (stable merge sort) */
        for (int i = 1; i < hs->nraw; i++) {
            hit_t x = hs->h[i];
            int j = i - 1;
            while (j >= 0 && hs->h[j].mm > x.mm) { hs->h[j + 1] = hs->h[j]; j--; }
            hs->h[j + 1] = x;
        }
        if (max_hits)
            for (int r = 0; r < 4; r++)
                if (hs->rank[r] > max_hits) { hs->n = 0; break; }
    }
}

/* ------------------------------------------------------------------------ */
/* single-end pairing, after correlatePairedEnds.pl                           */

static int is_rc(const char *ref) { return !strncasecmp(ref, "RC_", 3); }

/* lower-case, remove the first "rc_" (as `$tmp =~ s/rc_//i`), look up */
static int ref_chrom(const genome_t *g, const char *ref) {
    char l[256];
    size_t n = strlen(ref);
    for (size_t i = 0; i <= n; i++) l[i] = (char)tolower((unsigned char)ref[i]);
    char *p = strstr(l, "rc_");
    if (p) memmove(p, p + 3, strlen(p + 3) + 1);
    return genome_find(g, l);
}

/* the single-end strand checks of check_match()/check_mult_match() */
static int se_conflict(const char *l, const char *r) {
    if (strlen(l) >= 3 && toupper((unsigned char)l[0]) != 'R' && toupper((unsigned char)l[1]) != 'C' &&
        l[2] != '_' && is_rc(r) && !strncasecmp(r + 3, l, 3))
        return 1;
    if (is_rc(r)) {
        size_t n = strlen(r + 3);
        if (strlen(l) >= n && !strncasecmp(l, r + 3, n)) return 1;
    }
    return 0;
}

/* check_mult_match() for single ends: distance score or -1 */
static int64_t mult_score(const hit_t *l, const hit_t *r, int64_t lsize, int64_t maxdist) {
    if (se_conflict(l->ref, r->ref)) return -1;
    int64_t d = l->coord - r->coord;
    d = (d < 0 ? -d : d) - lsize;
    if (d > maxdist) return -1;
    return d;
}

typedef struct {
    int part;       /* 0 left, 1 right */
    int chrom;
    int rc;         /* fragment counted on the reverse strand */
    int64_t start;  /* 1-based, in strand coordinates */
} frag_t;

typedef struct {
    uint64_t reads;
    uint64_t nm[2], u[2], rep[2], u_mm[2][4];
    uint64_t cls[3][3];             /* [left NM/U/R][right NM/U/R] */
    uint64_t resolved[3][3];        /* pairs in which both fragments are kept */
    uint64_t frags[2], bases, c_calls, t_calls, other_calls, unknown_ref;
    uint64_t sites[3];
} stats_t;

static int cls_of(int n) { return n == 0 ? 0 : n == 1 ? 1 : 2; }

static int pair_fragments(const genome_t *g, const hits_t *L, const hits_t *R, int64_t lsize,
                          int64_t libsize, int trust2, int legacy, frag_t *out, stats_t *st) {
    int lm = L->n, rm = R->n, nf = 0;
    const int64_t BIG = 100000000;
    int lc = cls_of(lm), rc = cls_of(rm);
    st->cls[lc][rc]++;
#define ADD(part_, hit_, rcflag_, chromref_)                                  \
    do {                                                                      \
        out[nf].part = (part_);                                               \
        out[nf].chrom = ref_chrom(g, (chromref_));                            \
        out[nf].rc = (rcflag_);                                               \
        out[nf].start = (hit_)->coord;                                        \
        nf++;                                                                 \
    } while (0)

    if (lm == 1 && rm == 1) {
        const hit_t *l = &L->h[0], *r = &R->h[0];
        int64_t d = l->coord - r->coord;
        d = (d < 0 ? -d : d) - lsize;
        int match = !se_conflict(l->ref, r->ref) && d <= libsize;
        ADD(0, l, is_rc(l->ref), l->ref);
        if (match) ADD(1, r, is_rc(l->ref), l->ref);   /* right takes the left's strand and sequence */
    } else if (lm == 0 && rm == 1) {
        if (trust2) ADD(1, &R->h[0], is_rc(R->h[0].ref), R->h[0].ref);
    } else if (lm == 1 && rm == 0) {
        ADD(0, &L->h[0], is_rc(L->h[0].ref), L->h[0].ref);
    } else if (lm == 1 && rm > 1) {
        const hit_t *l = &L->h[0], *best = NULL;
        int64_t score = BIG;
        ADD(0, l, is_rc(l->ref), l->ref);
        for (int i = 0; i < rm; i++) {
            int64_t s = mult_score(l, &R->h[i], lsize, libsize);
            if (s == -1 || s > score) continue;
            if (s < score) { score = s; best = &R->h[i]; }
        }
        if (best && score >= 0 && score <= libsize) ADD(1, best, is_rc(best->ref), best->ref);
    } else if (lm > 1 && rm == 1) {
        const hit_t *r = &R->h[0], *best = NULL;
        int64_t score = BIG;
        for (int i = 0; i < lm; i++) {
            int64_t s = mult_score(&L->h[i], r, lsize, libsize);
            if (s == -1 || s > score) continue;
            if (s < score) { score = s; best = &L->h[i]; }
        }
        if (best && score >= 0 && score <= libsize) {
            int rcl = is_rc(best->ref);
            ADD(0, best, rcl, best->ref);
            /* historical error: paired-end convention (opposite strand) */
            ADD(1, r, legacy ? !rcl : rcl, best->ref);
        }   /* unresolved: nothing is kept (random assignment is not supported) */
    } else if (lm > 1 && rm > 1) {
        const hit_t *lb = NULL, *rb = NULL;
        int64_t bestscore = BIG;
        for (int i = 0; i < lm; i++) {
            const hit_t *b = NULL;
            int64_t score = BIG;
            for (int j = 0; j < rm; j++) {
                int64_t s = mult_score(&L->h[i], &R->h[j], lsize, libsize);
                if (s == -1 || s > score) continue;
                if (s < score) { score = s; b = &R->h[j]; }
            }
            if (!b) continue;
            if (score < bestscore) { bestscore = score; lb = &L->h[i]; rb = b; }
        }
        if (lb && bestscore >= 0 && bestscore <= libsize) {
            ADD(0, lb, is_rc(lb->ref), lb->ref);
            ADD(1, rb, is_rc(lb->ref), lb->ref);
        }
    }
#undef ADD
    if (nf == 2) st->resolved[lc][rc]++;
    return nf;
}

/* countMethylation.pl, /1 reads: count C/T at reference cytosines of a fragment */
static void count_fragment(genome_t *g, const frag_t *f, const char *seq, int64_t len, int legacy, stats_t *st) {
    if (f->chrom < 0) { st->unknown_ref++; return; }
    chrom_t *c = &g->v[f->chrom];
    int64_t n = legacy ? len - 1 : len;     /* historical: last base never examined */
    st->frags[f->part]++;
    for (int64_t j = 0; j < n; j++) {
        int64_t i = f->start + j;           /* strand coordinate */
        int64_t pos = f->rc ? c->len - i + 1 : i;
        if (pos < 1 || pos > c->len) continue;
        char refb = c->seq[pos - 1];
        int is_c = f->rc ? (refb == 'G' || refb == 'g') : (refb == 'C' || refb == 'c');
        if (!is_c) continue;
        st->bases++;
        char b = seq[j];
        /* for reverse-strand fragments the read is already in reverse-strand orientation */
        if (b == 'C' || b == 'c') { c->c[pos]++; st->c_calls++; }
        else if (b == 'T' || b == 't') { c->t[pos]++; st->t_calls++; }
        else st->other_calls++;
    }
}

/* context of the cytosine at 1-based pos on the given strand (countMethylation.pl) */
static const char *context_of(const chrom_t *c, int64_t pos, int rc) {
    /* reference padded with NN on both sides; 'H' is anything but G (C on the other strand) */
#define B(p) ((p) >= 1 && (p) <= c->len ? c->seq[(p) - 1] : 'N')
    if (!rc) {
        char n1 = B(pos + 1), n2 = B(pos + 2);
        if (n1 == 'G' || n1 == 'g') return "CG";
        if (n2 == 'G' || n2 == 'g') return "CHG";
        return "CHH";
    } else {
        char n1 = B(pos - 1), n2 = B(pos - 2);
        if (n1 == 'C' || n1 == 'c') return "CG";
        if (n2 == 'C' || n2 == 'c') return "CHG";
        return "CHH";
    }
#undef B
}

static char *put_u64(char *p, uint64_t v) {
    char tmp[24];
    int k = 0;
    do { tmp[k++] = (char)('0' + v % 10); v /= 10; } while (v);
    while (k) *p++ = tmp[--k];
    return p;
}

static void write_sites(genome_t *g, FILE *out, stats_t *st) {
    char *buf = xmalloc(1 << 20);
    size_t used = 0;
    fputs("chrom\tpos\tstrand\tcontext\tc\tt\n", out);
    for (int k = 0; k < g->n; k++) {
        chrom_t *c = &g->v[k];
        size_t nlen = strlen(c->name);
        for (int64_t pos = 1; pos <= c->len; pos++) {
            uint32_t cc = c->c[pos], tt = c->t[pos];
            if (!(cc | tt)) continue;
            char refb = c->seq[pos - 1];
            int rc = (refb == 'G' || refb == 'g');
            const char *ctx = context_of(c, pos, rc);
            if (used + nlen + 128 > (1 << 20)) { fwrite(buf, 1, used, out); used = 0; }
            char *p = buf + used;
            memcpy(p, c->name, nlen); p += nlen; *p++ = '\t';
            p = put_u64(p, (uint64_t)pos); *p++ = '\t';
            *p++ = rc ? '-' : '+'; *p++ = '\t';
            size_t cl = strlen(ctx); memcpy(p, ctx, cl); p += cl; *p++ = '\t';
            p = put_u64(p, cc); *p++ = '\t';
            p = put_u64(p, tt); *p++ = '\n';
            used = (size_t)(p - buf);
            st->sites[ctx[1] == 'G' ? 0 : ctx[2] == 'G' ? 1 : 2]++;
        }
    }
    fwrite(buf, 1, used, out);
    free(buf);
}

static void write_summary(const char *path, const stats_t *st, int legacy) {
    FILE *f = fopen(path, "w");
    if (!f) die("cannot write %s: %s", path, strerror(errno));
    const char *cn[3] = {"NM", "U", "R"};
    fprintf(f, "key\tvalue\n");
    fprintf(f, "mode\t%s\n", legacy ? "legacy" : "corrected");
    fprintf(f, "reads\t%" PRIu64 "\n", st->reads);
    for (int s = 0; s < 2; s++) {
        const char *side = s ? "right" : "left";
        fprintf(f, "%s_NM\t%" PRIu64 "\n", side, st->nm[s]);
        fprintf(f, "%s_unique\t%" PRIu64 "\n", side, st->u[s]);
        for (int m = 0; m < 4; m++) fprintf(f, "%s_unique_%dmm\t%" PRIu64 "\n", side, m, st->u_mm[s][m]);
        fprintf(f, "%s_repeat\t%" PRIu64 "\n", side, st->rep[s]);
    }
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            fprintf(f, "pairs_%s/%s\t%" PRIu64 "\n", cn[a], cn[b], st->cls[a][b]);
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            if (a && b) fprintf(f, "pairs_%s/%s_both_kept\t%" PRIu64 "\n", cn[a], cn[b], st->resolved[a][b]);
    fprintf(f, "fragments_left\t%" PRIu64 "\n", st->frags[0]);
    fprintf(f, "fragments_right\t%" PRIu64 "\n", st->frags[1]);
    fprintf(f, "fragments_unknown_reference\t%" PRIu64 "\n", st->unknown_ref);
    fprintf(f, "cytosine_bases_examined\t%" PRIu64 "\n", st->bases);
    fprintf(f, "calls_C\t%" PRIu64 "\n", st->c_calls);
    fprintf(f, "calls_T\t%" PRIu64 "\n", st->t_calls);
    fprintf(f, "calls_other\t%" PRIu64 "\n", st->other_calls);
    fprintf(f, "sites_CG\t%" PRIu64 "\n", st->sites[0]);
    fprintf(f, "sites_CHG\t%" PRIu64 "\n", st->sites[1]);
    fprintf(f, "sites_CHH\t%" PRIu64 "\n", st->sites[2]);
    if (fclose(f)) die("write error on %s", path);
}

static void splice(const char *seq, size_t seqlen, int s0, int s1, char *out, int64_t *outlen) {
    /* Perl substr($seq, s0-1, s1-s0+1) */
    size_t off = (size_t)(s0 - 1), n = (size_t)(s1 - s0 + 1);
    if (off > seqlen) { out[0] = 0; *outlen = 0; return; }
    if (off + n > seqlen) n = seqlen - off;
    memcpy(out, seq + off, n);
    out[n] = 0;
    *outlen = (int64_t)n;
}

static int cmd_call(int argc, char **argv) {
    const char *ref = NULL, *lpre = NULL, *rpre = NULL, *sites = "-", *summary = NULL;
    int nchunks = 0, read_size = 0, ls0 = 0, ls1 = 0, rs0 = 0, rs1 = 0, max_hits = 0, trust2 = 0, legacy = 0;
    int64_t libsize = 0;
    int i = 0;
    for (; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "--reference") && i + 1 < argc) ref = argv[++i];
        else if (!strcmp(a, "--chunks") && i + 1 < argc) nchunks = atoi(argv[++i]);
        else if (!strcmp(a, "--left") && i + 1 < argc) lpre = argv[++i];
        else if (!strcmp(a, "--right") && i + 1 < argc) rpre = argv[++i];
        else if (!strcmp(a, "--read-size") && i + 1 < argc) read_size = atoi(argv[++i]);
        else if (!strcmp(a, "--left-splice") && i + 2 < argc) { ls0 = atoi(argv[++i]); ls1 = atoi(argv[++i]); }
        else if (!strcmp(a, "--right-splice") && i + 2 < argc) { rs0 = atoi(argv[++i]); rs1 = atoi(argv[++i]); }
        else if (!strcmp(a, "--max-hits") && i + 1 < argc) max_hits = atoi(argv[++i]);
        else if (!strcmp(a, "--library-size") && i + 1 < argc) libsize = atoll(argv[++i]);
        else if (!strcmp(a, "--trust-dash-2")) trust2 = 1;
        else if (!strcmp(a, "--legacy")) legacy = 1;
        else if (!strcmp(a, "--sites") && i + 1 < argc) sites = argv[++i];
        else if (!strcmp(a, "--summary") && i + 1 < argc) summary = argv[++i];
        else if (a[0] == '-' && a[1] == '-') die("call: unknown or incomplete option %s", a);
        else break;
    }
    if (!ref || !lpre || !rpre || nchunks < 1 || i >= argc || ls0 < 1 || ls1 < ls0 || rs0 < 1 || rs1 < rs0)
        die("usage: call --reference REF --chunks N --left P --right Q --read-size L "
            "--left-splice a b --right-splice c d [--max-hits K] [--library-size D] "
            "[--trust-dash-2] [--legacy] [--sites FILE] [--summary FILE] READS...");
    (void)read_size;

    genome_t g;
    genome_load(&g, ref);

    chunk_t *lc = xcalloc(nchunks, sizeof(chunk_t)), *rc = xcalloc(nchunks, sizeof(chunk_t));
    for (int k = 0; k < nchunks; k++) {
        chunk_t *cs[2] = {&lc[k], &rc[k]};
        const char *pre[2] = {lpre, rpre};
        for (int s = 0; s < 2; s++) {
            snprintf(cs[s]->path, sizeof cs[s]->path, "%s.%d.out", pre[s], k);
            cs[s]->gz = gzopen(cs[s]->path, "rb");
            if (!cs[s]->gz) die("cannot open %s: %s", cs[s]->path, strerror(errno));
            gzbuffer(cs[s]->gz, 1 << 20);
            chunk_advance(cs[s]);
        }
    }

    reader_t r;
    reader_open(&r, argv + i, argc - i);
    fqrec_t *q = xmalloc(sizeof *q);
    hits_t *L = xmalloc(sizeof *L), *R = xmalloc(sizeof *R);
    char *lseq = xmalloc(LINEBUF), *rseq = xmalloc(LINEBUF);
    stats_t st;
    memset(&st, 0, sizeof st);
    frag_t fr[2];

    while (fastq_next(&r, q)) {
        int k = (int)(st.reads % (uint64_t)nchunks);
        st.reads++;
        collect_hits(&lc[k], q->name, L, max_hits);
        collect_hits(&rc[k], q->name, R, max_hits);
        const hits_t *H[2] = {L, R};
        for (int s = 0; s < 2; s++) {
            if (H[s]->n == 0) st.nm[s]++;
            else if (H[s]->n == 1) { st.u[s]++; if (H[s]->h[0].mm < 4) st.u_mm[s][H[s]->h[0].mm]++; }
            else st.rep[s]++;
        }
        int64_t llen, rlen;
        splice(q->seq, q->seqlen, ls0, ls1, lseq, &llen);
        splice(q->seq, q->seqlen, rs0, rs1, rseq, &rlen);
        int nf = pair_fragments(&g, L, R, llen, libsize, trust2, legacy, fr, &st);
        for (int f = 0; f < nf; f++)
            count_fragment(&g, &fr[f], fr[f].part ? rseq : lseq, fr[f].part ? rlen : llen, legacy, &st);
    }
    for (int k = 0; k < nchunks; k++) {
        if (lc[k].have) die("%s:%ld: bowtie output not consumed (read '%.60s' not in input order)", lc[k].path, lc[k].lineno, lc[k].line);
        if (rc[k].have) die("%s:%ld: bowtie output not consumed (read '%.60s' not in input order)", rc[k].path, rc[k].lineno, rc[k].line);
        gzclose(lc[k].gz);
        gzclose(rc[k].gz);
    }

    FILE *out = strcmp(sites, "-") ? fopen(sites, "w") : stdout;
    if (!out) die("cannot write %s: %s", sites, strerror(errno));
    setvbuf(out, NULL, _IOFBF, 1 << 20);
    write_sites(&g, out, &st);
    if (out != stdout ? fclose(out) : fflush(out)) die("write error on %s", sites);
    if (summary) write_summary(summary, &st, legacy);
    return 0;
}

int main(int argc, char **argv) {
    if (argc >= 2 && !strcmp(argv[1], "prepare")) return cmd_prepare(argc - 2, argv + 2);
    if (argc >= 2 && !strcmp(argv[1], "call")) return cmd_call(argc - 2, argv + 2);
    if (argc >= 2 && !strcmp(argv[1], "--version")) { puts("dzmeth-bscall 0.1.0"); return 0; }
    fprintf(stderr, "usage: dzmeth-bscall {prepare|call} [options]   (see source header)\n");
    return 2;
}

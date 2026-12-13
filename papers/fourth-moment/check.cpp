// Exact integer certificate for the two-qubit fourth moment. C++17.
// Pauli letters I,X,Y,Z have indices 0,1,2,3. A pair has index 4*left+right.
// The output Pauli labels are the second index of a Transfer matrix.
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>

using Int = long long;
static_assert(INT_MAX >= 2147483647 && LLONG_MAX >= 9223372036854775807LL);

void require(bool ok, const char *where) {
    if (!ok) {
        fprintf(stderr, "FAILED at %s\n", where);
        exit(1);
    }
}

int phase(int i, int j) {
    // i*j in the Pauli basis has phase (imaginary unit)^phase(i,j).
    if (!i || !j || i == j) return 0;
    return j == i % 3 + 1 ? 1 : -1;
}
int sign_table[16][16];   // zero for commuting pairs, sign of -i P A otherwise

struct Pair { int x = 0, y = 0; };
struct Transfer { Pair t[16][16]; };

Transfer identity() {
    Transfer u{};
    for (int j = 0; j < 16; ++j) u.t[j][j].x = 1;
    return u;
}

// Amplitudes after k gates have the form (x + y sqrt(2))/sqrt(2)^k.
void rotate(const Transfer &u, Transfer &next, int p) {
    for (int j = 0; j < 16; ++j) {
        for (int i = 0; i < 16; ++i) {
            Pair a = u.t[j][i];
            int z = sign_table[p][i];
            if (z) {
                Pair b = u.t[j][i ^ p];
                next.t[j][i] = {a.x - z*b.x, a.y - z*b.y};
            } else {
                next.t[j][i] = {2*a.y, a.x};
            }
        }
    }
}

struct Moments { Int C, c, J, j, den; };
Moments moments(const Transfer &u, int k) {
    Int C = 0, c = 0, H = 0, h = 0;
    for (int j = 0; j < 16; ++j) {
        Pair w[16];
        for (int i = 0; i < 16; ++i) {
            int a = u.t[j][i].x, b = u.t[j][i].y;
            int x = a*a + 2*b*b, y = 2*a*b;
            w[i] = {x,y};
            C += x*x + 2*y*y;
            c += 2*x*y;
            if (x == 0) continue;
            for (int r = 0; r < i; ++r) {
                if (sign_table[i][r]) {
                    H += x*w[r].x + 2*y*w[r].y;
                    h += x*w[r].y + y*w[r].x;
                }
            }
        }
    }
    Int den = 1LL << (2*k);
    return {C, c, 4*den - H, -h, den};
}

bool negative(Int x, Int y) {
    // Exact sign of x + y sqrt(2).
    return x < 0 ? (y <= 0 || 2*y*y < x*x) : (y < 0 && 2*y*y > x*x);
}

int words[7], hits[7];
constexpr int minimum[7] = {220,123,58,20,0,0,10};
constexpr int multiplicity[7] = {1,1,6,72,144,1248,384};

void visit(const Transfer &u, int k) {
    ++words[k];
    Moments m = moments(u, k);
    Int x = 38*m.C - 6*m.J - (364 - 43*k + minimum[k])*m.den;
    Int y = 38*m.c - 6*m.j;
    require(!negative(x, y), "supporting inequality");
    if (x == 0 && y == 0) ++hits[k];
    if (k == 6) return;
    for (int p = 1; p <= (k ? 15 : 1); ++p) {
        Transfer next;
        rotate(u, next, p);
        visit(next, k+1);
    }
}

void mixture() {
    constexpr int axes[3][5] = {{4,1,8,2,0}, {4,1,15,8,2}, {4,1,8,2,5}};
    constexpr int weights[3] = {90,31,180};
    constexpr int c64[3] = {324,244,247}, j64[3] = {4,-44,-25};
    Int totalC = 0, totalJ = 0, totalK = 0;
    for (int i = 0; i < 3; ++i) {
        Transfer u = identity();
        int k = 0;
        for (int p : axes[i]) {
            if (!p) break;
            Transfer next;
            rotate(u, next, p);
            u = next;
            ++k;
        }
        Moments v = moments(u, k);
        require(v.c == 0 && v.j == 0 && 64*v.C == c64[i]*v.den
                && 64*v.J == j64[i]*v.den, "circuit row");
        totalC += weights[i]*c64[i];
        totalJ += weights[i]*j64[i];
        totalK += weights[i]*k;
    }
    require(14*totalC == 59*301*64 && 7*totalJ == -2*301*64
            && totalK == 1415, "weighted fourth moment and cost");
    puts("Three-word design and mean cost 1415/301 verified");
}

// Arbitrary angles. Ignore all possible cancellations, also at zero angles.
constexpr int scale = 720720; // lcm(1,...,16)
int support_min = 17*scale;
void supports(const unsigned masks[16], int k) {
    if (k == 4) {
        int sum = 0;
        for (int j = 0; j < 16; ++j) {
            int size = 0;
            for (int i = 0; i < 16; ++i) size += (masks[j] >> i) & 1u;
            sum += scale / size;
        }
        if (sum < support_min) support_min = sum;
        return;
    }
    for (int p = 1; p <= (k ? 15 : 1); ++p) {
        unsigned next[16];
        for (int j = 0; j < 16; ++j) {
            next[j] = masks[j];
            for (int i = 0; i < 16; ++i) {
                if ((masks[j] & (1u << i)) && sign_table[p][i])
                    next[j] |= 1u << (i ^ p);
            }
        }
        supports(next, k+1);
    }
}

// Fixed middle circuit. Values a = A/2 and b = B/2 on a 3 by 3 grid.
// Every label is tracked even when its weight vanishes at a grid point.
void fixed_middle(int A, int B) {
    const int axes[5] = {1,4,8,15,3}, cosine[5] = {A,1,1,1,B};
    Int C = 0, J = 4*1024;
    for (int j = 0; j < 16; ++j) {
        int w[16] = {};
        unsigned labels = 1u << j;
        w[j] = 1;
        for (int t = 0; t < 5; ++t) {
            int p = axes[t];
            int next[16] = {};
            unsigned seen = 0;
            auto emit = [&](int label, int value) {
                require(!(seen & (1u << label)), "fixed-word collision");
                seen |= 1u << label;
                next[label] = value;
            };
            for (int i = 0; i < 16; ++i) {
                if (!(labels & (1u << i))) continue;
                if (sign_table[p][i]) {
                    emit(i, cosine[t]*w[i]);
                    emit(i ^ p, (2-cosine[t])*w[i]);
                } else emit(i, 2*w[i]);
            }
            for (int i = 0; i < 16; ++i) w[i] = next[i];
            labels = seen;
        }
        for (int i = 0; i < 16; ++i) {
            C += w[i]*w[i];
            for (int r = 0; r < i; ++r)
                if (sign_table[i][r]) J -= w[i]*w[r];
        }
    }
    int x = (A-1)*(A-1), y = (B-1)*(B-1);
    require(448*C == 1024*(32*59 - 145 + 581*x + 525*y + 175*x*y),
            "fixed-word polynomial C");
    require(448*J == 1024*(-128 + 23 + 133*x - 147*y - 49*x*y),
            "fixed-word polynomial J");
}

int main() {
    unsigned masks[16];
    for (int i = 0; i < 16; ++i) {
        masks[i] = 1u << i;
        for (int j = 0; j < 16; ++j) {
            int p = phase(i/4,j/4) + phase(i%4,j%4);
            sign_table[i][j] = (p == 1 || p == -1) ? p : 0;
        }
    }
    mixture();
    for (int A = 0; A < 3; ++A)
        for (int B = 0; B < 3; ++B) fixed_middle(A, B);
    require(-145*84*257 + 581*5*257 + 525*53*84 + 175*5*53 == 0
            && 23*84*257 + 133*5*257 - 147*53*84 - 49*5*53 == 0,
            "fixed-word common zero");
    puts("Single middle word verified");
    supports(masks, 0);
    require(support_min == 1801*(scale/420), "four-rotation support bound");
    puts("Four-rotation support minimum 1801/420 verified");
    visit(identity(), 0);
    int target = 1;
    for (int k = 0; k <= 6; ++k) {
        if (k > 1) target *= 15;
        require(words[k] == target && hits[k] == multiplicity[k], "counts");
        printf("k=%d  words=%d  minimum=%d  hits=%d\n",
               k, words[k], minimum[k], hits[k]);
    }
    puts("PASS");
    return 0;
}

// Last-occurrence dedup, built for CPU time.
//
// One backward byte scan over the input buffer: the first time a line is
// met from the end is its last occurrence, so kept lines are compacted
// downward into the same buffer and the answer is one subarray write.
// Membership lives in a custom open-addressing table sized from the line
// density of a leading sample (grown at 70% load). Lines of at most six
// bytes are packed exactly into the table key, so they need no byte
// compare; longer lines store their compacted offset and length and are
// compared byte for byte. The FNV-1a hash uses a nonstandard seed so
// planted collisions for the usual seed do not cluster.
const fs = require('node:fs');

const name = fs.readdirSync('/input')[0];
const buf = fs.readFileSync('/input/' + name);
const n = buf.length;

// Estimate the line count from LF density in a leading sample; small
// files skip the extra pass and size from their byte count instead.
let estLines = n / 3;
if (n > 65536) {
  const sample = Math.min(n, 131072);
  let lf = 0;
  for (let i = 0; i < sample; i++) if (buf[i] === 10) lf++;
  estLines = lf > 0 ? (n * lf) / sample : 1;
}
if (estLines > 2000000) estLines = 2000000; // spec line bound
let cap = 1024;
while (cap < estLines * 1.45) cap <<= 1;
let mask = cap - 1;
let growAt = (cap * 0.7) | 0;
let keys = new Float64Array(cap).fill(-1); // -1 empty; >=0 packed short line; < -1: -(dest+2)
let lens = new Int32Array(cap); // length, for long lines only
let inserts = 0;
const seed = 0x9e3779b1 | 0;

let w = n; // kept lines are compacted into buf[w..n]
let end = n - 1; // index of the LF ending the current line
for (;;) {
  let s = end - 1;
  let h = seed;
  let pack = 0;
  let c = 0;
  while (s >= 0) {
    const b = buf[s];
    if (b === 10) break;
    h = Math.imul(h ^ b, 0x01000193);
    if (c < 6) { pack = pack * 256 + b; c++; }
    s--;
  }
  s++;
  const len = end - s;

  if (inserts >= growAt) {
    const oldKeys = keys, oldLens = lens, oldCap = cap;
    cap <<= 1; mask = cap - 1; growAt = (cap * 0.7) | 0;
    keys = new Float64Array(cap).fill(-1);
    lens = new Int32Array(cap);
    for (let i = 0; i < oldCap; i++) {
      const k = oldKeys[i];
      if (k === -1) continue;
      let hh = seed;
      if (k >= 0) {
        const l = Math.floor(k / 281474976710656);
        let p = k - l * 281474976710656;
        const bytes = [];
        for (let j = 0; j < l; j++) { bytes.push(p % 256); p = Math.floor(p / 256); }
        for (let j = l - 1; j >= 0; j--) hh = Math.imul(hh ^ bytes[j], 0x01000193);
      } else {
        const os = -k - 2, l = oldLens[i];
        for (let j = l - 1; j >= 0; j--) hh = Math.imul(hh ^ buf[os + j], 0x01000193);
      }
      let idx = (hh ^ (hh >>> 13)) & mask;
      while (keys[idx] !== -1) idx = (idx + 1) & mask;
      keys[idx] = k;
      lens[idx] = oldLens[i];
    }
  }

  let idx = (h ^ (h >>> 13)) & mask;
  if (len <= 6) {
    const key = pack + len * 281474976710656; // len in the high bits: exact
    for (;;) {
      const k = keys[idx];
      if (k === -1) {
        keys[idx] = key;
        inserts++;
        const dest = w - len - 1;
        if (dest !== s) for (let i = len; i >= 0; i--) buf[dest + i] = buf[s + i];
        w = dest;
        break;
      }
      if (k === key) break;
      idx = (idx + 1) & mask;
    }
  } else {
    for (;;) {
      const k = keys[idx];
      if (k === -1) {
        const dest = w - len - 1;
        keys[idx] = -(dest + 2);
        lens[idx] = len;
        inserts++;
        if (dest !== s) {
          if (len <= 16) for (let i = len; i >= 0; i--) buf[dest + i] = buf[s + i];
          else buf.copyWithin(dest, s, end + 1);
        }
        w = dest;
        break;
      }
      if (k < -1 && lens[idx] === len) {
        const os = -k - 2;
        let i = 0;
        while (i < len && buf[os + i] === buf[s + i]) i++;
        if (i === len) break;
      }
      idx = (idx + 1) & mask;
    }
  }
  if (s === 0) break;
  end = s - 1;
}

fs.writeFileSync('/output/' + name.slice(0, -3) + '.out', buf.subarray(w));

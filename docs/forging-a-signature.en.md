# Forging a signature

*A transcript of `break_ecc --explain`, the elliptic-curve demonstration in this
repository. Nothing here is a summary or a rewrite: it is what the program printed on
14 August 2026. The only edits are markdown formatting and the removal of the three
`written to ...` progress lines, which say where `--dir` put the files. Regenerate it
with*

```sh
cmake -S host -B build -G Ninja && cmake --build build
./build/break_ecc --explain --dir /tmp/demo
```

*A Spanish translation is in [`forging-a-signature.es.md`](forging-a-signature.es.md).*

---

What follows is a signature being forged. Not a signature copied, and not a system
misconfigured - a valid signature on a document its supposed author never saw, made by
working out their private key from information they published on purpose.

It is done on a key small enough to be broken in two seconds, and the last section is
about the distance between that key and a real one. The point of the exercise is not
that this is possible today. It is that the thing being relied on is a computation being
hard, and hard is not the same as impossible, and computations get easier.

## 1. A wallet, and a transaction it signed

A wallet is two numbers, generated together and never separated. One is kept - the
private key - and one is published: the public key. On this kind of chain the public key
*is* the account. There is no registry, no username, no bank behind it; whoever knows the
private key is the owner, by definition and by the only mechanism there is.

The two are related by an operation that is quick in one direction and believed to be
hopeless in the other. Take a fixed point on a curve, add it to itself as many times as
the private key says, and you get the public key. Going back - being handed the result
and asked how many times - is the problem this whole demonstration is about.

It is worth being exact about what the security claim is. Nobody has proved that going
back is hard. What is known is that decades of people trying have not found a quick way
on an ordinary computer. That is the entire foundation, and it is a reasonable one, but
it is an empirical claim rather than a mathematical guarantee.

```
curve         -x^2 + y^2 = 1 + 8 x^2 y^2  (mod 61)
              the Ed25519 equation, over a 6-bit prime
generator     G = (1, 28), of order 64
private key   k = 37
public key    P = kG = (51, 41)
```

These are the two files. On a server they would be exactly this, with 32 bytes of key
where these have one:

```
private.pem
  -----BEGIN TOY EC PRIVATE KEY-----
  MAwCAQEEASUDBAAEMyk=
  -----END TOY EC PRIVATE KEY-----

public.pem
  -----BEGIN TOY EC PUBLIC KEY-----
  MAYDBAAEMyk=
  -----END TOY EC PUBLIC KEY-----
```

The encoding is the real one - the same DER structure and the same base64 wrapper as
RFC 5915, which is why openssl will read the structure of that file. It will refuse to
load it as a key, and correctly: no toolkit knows a curve over a 6-bit prime, because
nobody would want one for anything but this.

Now a transaction. Signing does not encrypt anything - the text stays readable, and that
is deliberate, because a ledger everyone can audit is the point. What the signature adds
is a number computed from the message and the private key together, such that anyone
holding only the public key can check it, and nobody without the private key can produce
it.

Two properties follow, and they are the ones that carry legal weight. The signature is
bound to this exact text, so a single character changed anywhere makes it fail. And it is
bound to this exact key, so its holder cannot afterwards say somebody else wrote it. That
second property has a name - non-repudiation - and it is the one that stops being true
later in this program.

```
transaction   "pay 10 to alice"
signature     R = (37, 12), s = 21
verifies      yes
```

That "yes" is the whole of the evidence. There is nothing else behind it: no witness, no
notary, no server that remembers. The assertion that this person authorised this transfer
rests entirely on the claim that only they could have produced that pair of numbers.

## 2. The private key is gone

```
rm /tmp/demo/private.pem
```

What a chain publishes, and what is left here:

```
public key   (51, 41)
signature    R = (37, 12), s = 21
```

Note that this is not a hashed address. Ed25519 public keys go into transactions in the
clear, so every key a chain has ever seen is already published.

That sentence deserves unpacking, because it is the part with consequences and it is easy
to skate over.

Some systems publish a shortened fingerprint of the public key rather than the key, and
only reveal the key itself when the account is first used. That buys a little cover. This
kind of chain does not do it: the public key sits in the transaction in the clear, and a
ledger is by construction permanent and replicated. So the material an attacker needs is
already in everyone's hands, has been since the day the account was used, and cannot be
withdrawn.

Which means there is no incident to detect and no breach to disclose. Nothing is stolen
when this attack happens. Everything it consumes was given away on purpose, by design,
years earlier.

## 3. Finding k from P

The usual explanation of what happens next is that a quantum computer tries every
possible key at once. That explanation is wrong, and the difference matters, because the
wrong version makes the threat sound both larger and vaguer than it is.

Trying every key is what a quantum computer is *bad* at. Against a well-chosen key of
this kind, brute force gets no real help: the best quantum search halves the number of
bits of work, so a scheme built to resist it simply uses a longer key and the matter is
closed. That is why symmetric encryption - the kind that protects a disk or a
connection - is not in serious trouble.

What breaks here is different and much narrower. Public-key cryptography of the sort
chains use is not built on a search being long; it is built on a specific piece of
arithmetic having no shortcut. In 1994 Peter Shor found the shortcut. It works only on a
quantum machine, and it works only on problems with a hidden repeating structure - which
is exactly what these keys have and what a random search does not.

The machine puts a register into a state that carries every candidate at once, and
then - this is the part with no everyday counterpart - arranges the arithmetic so that
the wrong candidates cancel each other out, the way two waves meeting out of step leave
flat water. What survives is not the answer. It is a pattern, and the answer is read off
the spacing of that pattern by ordinary arithmetic afterwards.

So the run below measures a pair of numbers. They are not the key. They stand in a fixed
relation to it, and one division recovers it.

```
18 qubits: 12 counting in two registers, 6 holding a point.
262144 amplitudes, 2.0 MB.

run 1   measured (14,  6) in 0.02 s   x has no inverse mod 64, try again
```

Every measurement carries the key, but only about half of them let it be extracted - the
division needed does not exist for the other half. Nothing has gone wrong; the answer is
simply unreadable this time, and the machine is asked again. An attacker has as many
attempts as they care to take.

```
run 2   measured (41, 45) in 0.02 s   ->  k = 45 * 25 mod 64 = 37
```

## 4. A transaction they never signed

The private key has been rebuilt from public information alone. Here is the file again,
reconstructed - not recovered from a backup, not extracted from a device, but derived:

```
recovered.pem
  -----BEGIN TOY EC PRIVATE KEY-----
  MAwCAQEEASUDBAAEMyk=
  -----END TOY EC PRIVATE KEY-----
```

```
recovered k   37   (the real one was 37)
new message   "pay 1000000 to me"
signature     R = (15, 56), s = 1

verified against the *original* public key (51, 41): ACCEPTED
```

### What that acceptance means

This is the sentence to take away, and it is worth reading slowly.

The forged signature is not a copy of the real one, and not a replay of an old
transaction. It is a new signature, on a document the owner never saw, and it is not
detectably different from a genuine one - because there is nothing to detect. It is
genuine. It was made with the same key, by the same arithmetic, and it passes the same
check for the same reason.

No forensic examination distinguishes the two. There is no forgery to find, in the sense
an expert would look for one. The check that was supposed to prove authorship now proves
only that somebody had the key, and the assumption that this meant the owner is what has
collapsed.

Two consequences follow that are not technical.

The first is that non-repudiation goes both ways once this is possible. It is not only
that an attacker can sign as the owner; it is that an owner can afterwards deny a genuine
signature and be right to point out that anyone could have made it. A scheme that can be
forged cannot convict and cannot exonerate.

The second concerns records already written. A signature made today does not become false
when the scheme is broken in twenty years, but it does stop being evidence, because from
that point on it could have been made by anyone. What preserves it is not the signature -
it is the ledger itself: an entry fixed in an ordered, replicated, timestamped record
that thousands of parties held before the break. The chain outlives the cryptography that
was originally used to authorise entries in it, and that is an argument for timestamping
and for keeping the history, not for panic.

## 5. Before anyone panics

That key was 6 bits. Ed25519 is 253. Two ways of counting what that costs, and they are
not the same count:

| key size | this demo (table oracle) | what a real machine needs (circuit oracle) |
|---|---|---|
| 6-bit | 18 qubits, 2 MB | ~70 qubits, 9 ZB |
| 253-bit (Ed25519) | no such table | ~2303 qubits, 10^685 GB |
| 256-bit (secp256k1) | no such table | ~2330 qubits, 10^693 GB |

Note the first row. Even at *six bits*, the version without the lookup table is 70
qubits, and simulating 70 qubits needs nine zettabytes - more storage than exists. And
the table does not scale at all: at 253 bits it would have 2^253 entries.

The right column is 9n + 2*ceil(log2 n) + 10 for an n-bit key, from the published
resource estimates. The 9n is the shape of the thing: a point is two n-bit coordinates,
and adding two points in superposition needs about nine n-bit registers of working space,
because every modular multiplication and inversion needs somewhere to put its
intermediate results and nothing can be thrown away - a quantum computer has no delete
key, only uncomputation.

This demo gets away with 18 because it does not build that circuit: 6 qubits index a
point in a 64-entry table, 12 more do the counting, and adding a point is applied as a
permutation of the table. So the left column is not a small version of the right one. It
is a different machine that happens to give the right answer at this size.

And these are *logical* qubits, each needing a thousand to ten thousand physical ones at
today's error rates. The largest machines announced are around a thousand physical,
uncorrected.

What is worth doing about it: the exposure is real but it is not today's, and the fix is
known - the signature scheme is a swap, not a redesign. What does not help is panic, and
what does not help either is pretending a 6-bit key falling over in two seconds means
anything about a 253-bit one.

### The honest version of the timeline

Nobody can give a date, and anybody who gives one confidently is selling something. What
can be said is what the gap consists of, which is more useful than a year.

A machine that does this needs on the order of two thousand qubits that stay correct for
the length of a long computation. Today's qubits do not: they hold their value for a
fraction of a second and are wrong often enough that a calculation this long would be
noise well before it finished. The fix for that is known - error correction, where many
unreliable physical qubits are combined into one reliable logical one - and at present
rates it costs somewhere between a thousand and ten thousand physical qubits per logical
one. That is the multiplier between the machines that exist and the machine in the last
column of that table.

So the estimate depends on engineering that has not been done, at a cost that is itself
an estimate. Published forecasts by serious people range from about ten years to about
thirty, and the honest summary is that the range is that wide because nobody knows.

### What actually follows from this

Four things, in the order they matter.

Encryption and signatures are exposed differently, and conflating them causes bad
decisions. Encrypted data can be copied today and opened whenever the machine arrives -
so anything that must stay confidential for decades is already at risk now, today, before
any such machine exists. Signatures do not work that way: a signature cannot be forged
before the machine exists. The exposure there is keys still in use when it does.

The replacement already exists. Signature schemes believed to resist this were
standardised in 2024, after an eight-year public competition. This is not research
waiting to happen; it is a component available to be fitted.

The hard part is migration, not mathematics. Keys are in wallets, hardware devices,
backups and printed sheets held by people who will not all be reachable. New signatures
are larger and slower, which changes formats and costs. For a ledger, the question worth
asking now is not which algorithm - it is whether the system can change algorithm at all
without rewriting its history. That property has a name, crypto-agility, and it is cheap
to design in and expensive to retrofit.

And the claim to resist, in both directions: quantum computing will not quietly end
blockchains, and neither is this nothing. It is a known, dated, fixable dependency in one
component, with a replacement on the shelf and a migration nobody has done yet.

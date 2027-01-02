# Errors

Damp refuses a wrong call while you compile it, and a design that cannot work with a status. This page lists both, with what to write in place of each wrong call.

Paste a compiler's message into the search box to find it here.

## A design that failed

A design returns a result with `.success` and `.status`, and a `constexpr` one that failed does not deploy: `Law<kRes, T>` stops the build and names the status. A design made at run time leaves its law with `valid()` false, and the law's tick returns 0. Each design's page says what gives each status there.

{statuses}

## A call that does not compile

The compiler prints several lines for a wrong call. The one to read has `static assertion failed` in it, and then the sentence below. Each entry has a call that is refused for it, and the same call put right. Damp's tests compile both, on these:

{plants}

{refusals}

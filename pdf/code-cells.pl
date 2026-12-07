#!/usr/bin/env perl
# Pre-pandoc filter for documents exported from a word processor: a code box
# comes out as a one-cell pipe table whose line breaks are vertical tabs
# (\x0b), which XeLaTeX rejects ("Text line contains an invalid character").
# Each such table is rewritten as a fenced R code block, with the vertical tabs
# turned back into newlines and the exporter's markdown escapes removed.
# Everything else passes through unchanged.
#
#   perl pdf/code-cells.pl < in.md | pandoc ...
use strict;
use warnings;

local $/;
my $doc = <STDIN>;
$doc =~ s{^\|[ \t]*([^\n]*\x0b[^\n]*?)[ \t]*\|?[ \t]*\n\|[ \t]*:?-+:?[ \t]*\|[ \t]*\n}{
  my $code = $1;
  $code =~ s/\x0b/\n/g;
  $code =~ s/\\([\\|<>_=*#\[\](){}\-+.!`"'~])/$1/g;
  "```r\n$code\n```\n"
}gme;
print $doc;

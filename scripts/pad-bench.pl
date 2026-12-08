#!/usr/bin/perl
# Padded bench inputs for `samx depad` (scripts/fetch-large.sh): a pad after every K-th base.
#   pad-bench.pl fa K  < ref.fa > padded.fa      (FASTA: '*' after every K-th base, 60 per line)
#   pad-bench.pl sam K < in.sam > padded.sam     (SAM on chr20: positions moved to padded
#       coordinates, a 1D over every pad a read spans; other @SQ lines, reads with I/N/P/=/X
#       operations and mates on other references are dropped)
# Depadding the result against padded.fa gives back the original positions and CIGARs.
use strict;
use warnings;

my ($mode, $k) = @ARGV;
die "usage: pad-bench.pl fa|sam K\n" unless defined $k && $k > 0;

if ($mode eq 'fa') {
    my ($buf, $out) = ('', '');
    my $flush = sub {
        my $all = shift;
        while (length($out) >= 60 || ($all && length $out)) {
            print substr($out, 0, 60, ''), "\n";
        }
    };
    while (<STDIN>) {
        chomp;
        if (/^>(\S+)/) {
            $out .= $buf; $buf = ''; $flush->(1);
            print ">$1\n";
            next;
        }
        $buf .= $_;
        while (length($buf) >= $k) {
            $out .= substr($buf, 0, $k, '') . '*';
        }
        $flush->(0);
    }
    $out .= $buf;
    $flush->(1);
    exit 0;
}

die "unknown mode $mode\n" unless $mode eq 'sam';
sub padded { my $q = $_[0] - 1; return $q + int($q / $k) + 1 }
while (<STDIN>) {
    if (/^\@/) {
        next if /^\@SQ/ && !/\tSN:chr20\t/;
        s/\tLN:(\d+)/"\tLN:" . ($1 + int($1 \/ $k))/e if /^\@SQ/;
        print;
        next;
    }
    chomp;
    my @f = split /\t/;
    next if $f[2] ne 'chr20' || $f[5] =~ /[INP=X]/;
    if ($f[5] ne '*') {
        my $p = $f[3] - 1;
        my ($started, @ops) = (0);
        my $add = sub {
            my ($l, $o) = @_;
            if (@ops && $ops[-1][1] eq $o) { $ops[-1][0] += $l } else { push @ops, [$l, $o] }
        };
        while ($f[5] =~ /(\d+)([MDSH])/g) {
            my ($l, $o) = ($1, $2);
            if ($o eq 'S' || $o eq 'H') { $add->($l, $o); next }
            while ($l > 0) {
                $add->(1, 'D') if $started && $p % $k == 0;
                my $t = $k - $p % $k;
                $t = $l if $l < $t;
                $add->($t, $o);
                $p += $t;
                $l -= $t;
                $started = 1;
            }
        }
        $f[5] = join '', map { "$_->[0]$_->[1]" } @ops;
    }
    $f[3] = padded($f[3]) if $f[3] > 0;
    if ($f[6] eq '=') {
        $f[7] = padded($f[7]) if $f[7] > 0;
    } elsif ($f[6] ne '*') {
        ($f[6], $f[7]) = ('*', 0);
    }
    print join("\t", @f), "\n";
}

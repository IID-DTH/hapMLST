#!/usr/bin/perl
use strict;
use warnings;
use autodie;


my $mlst_file = shift || die "Usage: $0 <mlst_matrix.tsv>\n";
my $snp_dir = "./snps";


my %gene_data; 
my %all_sites;  

opendir(my $dh, $snp_dir);
while (my $file = readdir($dh)) {
    next unless $file =~ /^(.+?)_pos_map\.tsv$/;
    my $gene = $1;
    
    open my $fh, '<', "$snp_dir/$file";
    my $header = <$fh>;
    chomp $header;
    my @cols = split /\t/, $header;
    

    while (<$fh>) {
        chomp;
        my ($pos) = split /\t/;
        $all_sites{$pos} = 1; 
    }
    seek $fh, 0, 0; 
    $header = <$fh>; 
    

    for my $i (1..$#cols) { 
        my $allele_key = $cols[$i];
        $gene_data{$gene}{$allele_key} = {};  
        

        while (<$fh>) {
            chomp;
            my @vals = split /\t/;
            my $pos = $vals[0];
            $gene_data{$gene}{$allele_key}{$pos} = $vals[$i] || 0;
        }
        seek $fh, 0, 0; 
        <$fh>;  
    }
    close $fh;
}
closedir $dh;

my @sites = sort keys %all_sites;

my %st_data;
open my $mlst_fh, '<', $mlst_file;
my $header = <$mlst_fh>;
chomp $header;
my @genes = split /\t/, $header;
shift @genes;

while (<$mlst_fh>) {
    chomp;
    my ($st, @alleles) = split /\t/;
    $st_data{$st} = { map { $genes[$_] => $alleles[$_] } 0..$#genes };
}
close $mlst_fh;

print "ST\t" . join("\t", @sites) . "\n";

foreach my $st (sort { $a <=> $b } keys %st_data) {
    print "ST_$st";
    
    my %site_values;
    foreach my $gene (@genes) {
        my $allele = $st_data{$st}{$gene} || 0;
        my $allele_key = "${gene}_$allele";
        
        next unless exists $gene_data{$gene}{$allele_key};
        
        while (my ($pos, $val) = each %{ $gene_data{$gene}{$allele_key} }) {
            $site_values{$pos} = $val;
        }
    }
    
    foreach my $site (@sites) {
        my $value = $site_values{$site} || 0;
        print "\t$value";
    }
    print "\n";
}
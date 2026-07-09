set outfile [open "RMSD.dat" w]

# Reference structure
mol new ref.pdb type pdb

# Structure to be aligned
set mol [mol new complex.pdb type pdb waitfor all]

#expr bs
set reference_bs [atomselect 0 "noh protein and resid 24 25 26 27 29 30 138 151 157 175 214 216"]
set compare_bs   [atomselect 1 "noh protein and resid 24 25 26 27 29 30 138 151 157 175 214 216"]

# RMSD calculation selection for ligand
set reference_ligand [atomselect 0 "resname B4P and noh"]
set aligned_ligand [atomselect 1 "resname B4P and noh"]

## Get the number of frames in the complex.pdb file
set num_steps [molinfo $mol get numframes]
for {set frame 0} {$frame < $num_steps} {incr frame} {
    $compare_bs frame $frame
    animate goto $frame
    set trans_mat [measure fit $compare_bs $reference_bs]
    $compare_bs move $trans_mat
    $aligned_ligand frame $frame
    $aligned_ligand move $trans_mat
    set rmsd_lig [measure rmsd $aligned_ligand $reference_ligand]
    puts $outfile "$frame $rmsd_lig"
}

close $outfile
quit

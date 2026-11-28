//Parameters for the coalescence simulation program : fastsimcoal.exe
3 samples to simulate :
//Population effective sizes (number of genes)
NPOP1          //0RmE
NPOP2          //1Rd
NPOP3          //2RmW
//Samples sizes and samples age 
36
36
36
//Growth rates	: negative growth implies population expansion
0
0
0
//Number of migration matrices : 0 implies no migration between demes
3
//Migration matrix 0
0.0000 MIG21 0.0000
MIG12 0.0000 MIG32
0.0000 MIG23 0.0000
//Migration matrix 1
0.000 0.000 0.000
0.000 0.000 0.000
0.000 0.000 0.000
//Migration matrix 2
0 0 0
0 0 0
0 0 0
//historical event: time, source, sink, migrants, new deme size, new growth rate, migration matrix index
3 historical event
TADMIX 1 0 m1 1 0 1
TADMIX 1 2 1 1 0 1
TDIV 2 0 1 RES 0 2
//Number of independent loci [chromosome] 
1 0
//Per chromosome: Number of contiguous linkage Block: a block is a set of contiguous loci
1
//per Block:data type, number of loci, per generation recombination and mutation rates and optional parameters
FREQ 1 0 3.75e-8 OUTEXP

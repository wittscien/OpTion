(* ::Package:: *)

subduction::usage = "subduction matrices.";
subductionLittle::usage = "subductionLittle[group,rep,r,\[Eta]tilde,\[Lambda]] gives the subduction matrices for little gropus.";
SubductionMultiplicity::usage = "SubductionMultiplicity[ptot,rep,J,parity] gives the occurrence count of rep in spin J with parity \"+\" or \"-\". Integer J uses the single-cover group with irreps such as \"T1+\" or \"E2\"; half-integer J uses the double-cover group with spinorial irreps such as \"G1+\", \"H-\", \"G2\" or \"K1\". Use MomToGroup's standard momentum directions.";
SubductionTable::usage = "SubductionTable[ptot,Jmax] returns an Association rep -> {{J,parity,multiplicity},...} for 0<=J<=Jmax and both parities. Integer Jmax gives integer J and single-cover irreps; half-integer Jmax (e.g. 7/2) gives half-integer J and the spinorial irreps of the double-cover group. Zero occurrences are omitted; empty irreps are retained.";


Begin["`Subduction`"];


(* Subduction *)
(* 2025.06.02: Discussion with Sasa: T1 and T2 has different basis and thus the subduction matrices from the HSC should be transformed. *)
(* [HSC] PRD 2010 Dudek; [Prelovsek] JHEP 2017 B.4 for Subscript[T, 1] and Subscript[T, 2] *)

(* Old, not good for T1 and T2 with J>=3. *)
(*subduction=Association[
{0,"A1"}->{{1}},
{1,"T1"}->{{-(1/Sqrt[2]),0,1/Sqrt[2]},{1/Sqrt[2],0,1/Sqrt[2]},{0,1,0}},
{2,"T2"}->{{0,1/Sqrt[2],0,1/Sqrt[2],0},{0,1/Sqrt[2],0,-(1/Sqrt[2]),0},{1/Sqrt[2],0,0,0,-(1/Sqrt[2])}},
{2,"E"}->{{0,0,1,0,0},{1/Sqrt[2],0,0,0,1/Sqrt[2]}},
{3,"T1"}->{{0,0,Sqrt[(3/8)],0,0,0,Sqrt[(5/8)]},{0,0,0,-1,0,0,0},{Sqrt[(5/8)],0,0,0,Sqrt[(3/8)],0,0}},
{3,"T2"}->{{0,0,Sqrt[(5/8)],0,0,0,-Sqrt[(3/8)]},{0,-(1/Sqrt[2]),0,0,0,-(1/Sqrt[2]),0},{Sqrt[(3/8)],0,0,0,-Sqrt[(5/8)],0,0}},
{3,"A2"}->{{0,1/Sqrt[2],0,0,0,-(1/Sqrt[2]),0}},
{4,"T1"}->{{0,0,0,-Sqrt[(7/8)],0,0,0,-(1/Sqrt[8]),0},{1/Sqrt[2],0,0,0,0,0,0,0,-(1/Sqrt[2])},{0,Sqrt[(1/8)],0,0,0,Sqrt[(7/8)],0,0,0}},
{4,"T2"}->{{0,0,0,-Sqrt[(1/8)],0,0,0,Sqrt[(7/8)],0},{0,0,1/Sqrt[2],0,0,0,-(1/Sqrt[2]),0,0},{0,Sqrt[(7/8)],0,0,0,-Sqrt[(1/8)],0,0,0}},
{4,"E"}->{{Sqrt[(7/24)],0,0,0,-Sqrt[(5/12)],0,0,0,Sqrt[(7/24)]},{0,0,1/Sqrt[2],0,0,0,1/Sqrt[2],0,0}},
{1/2,"G1"}->{{1,0},{0,1}},
{3/2,"H"}->{{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}},
{5/2,"H"}->{{0,Sqrt[1/6],0,0,0,Sqrt[5/6]},{0,0,-1,0,0,0},{0,0,0,1,0,0},{-Sqrt[(5/6)],0,0,0,-Sqrt[(1/6)],0}},
{5/2,"G2"}->{{Sqrt[1/6],0,0,0,-Sqrt[(5/6)],0},{0,-Sqrt[(5/6)],0,0,0,Sqrt[1/6]}}
];
*)

subduction=Association[
{0,"A1"}->{{1}},
{1,"T1"}->{{-(1/Sqrt[2]),0,1/Sqrt[2]},{1/Sqrt[2],0,1/Sqrt[2]},{0,1,0}},
{2,"T2"}->{{0,1/Sqrt[2],0,1/Sqrt[2],0},{0,1/Sqrt[2],0,-(1/Sqrt[2]),0},{1/Sqrt[2],0,0,0,-(1/Sqrt[2])}},
{2,"E"}->{{0,0,1,0,0},{1/Sqrt[2],0,0,0,1/Sqrt[2]}},
{3,"T1"}->{{Sqrt[(5/16)],0,-Sqrt[(3/16)],0,Sqrt[(3/16)],0,-Sqrt[(5/16)]},{Sqrt[(5/16)],0,Sqrt[(3/16)],0,Sqrt[(3/16)],0,Sqrt[(5/16)]},{0,0,0,-1,0,0,0}},
{3,"T2"}->{{Sqrt[(3/16)],0,Sqrt[(5/16)],0,-Sqrt[(5/16)],0,-Sqrt[(3/16)]},{-Sqrt[(3/16)],0,Sqrt[(5/16)],0,Sqrt[(5/16)],0,-Sqrt[(3/16)]},{0,-(1/Sqrt[2]),0,0,0,-(1/Sqrt[2]),0}},
{3,"A2"}->{{0,1/Sqrt[2],0,0,0,-(1/Sqrt[2]),0}},
{4,"A1"}->{{Sqrt[5/24],0,0,0,Sqrt[7/12],0,0,0,Sqrt[5/24]}},
{4,"T1"}->{{0,Sqrt[(1/16)],0,Sqrt[(7/16)],0,Sqrt[(7/16)],0,1/Sqrt[16],0},{0,Sqrt[(1/16)],0,-Sqrt[(7/16)],0,Sqrt[(7/16)],0,-(1/Sqrt[16]),0},{1/Sqrt[2],0,0,0,0,0,0,0,-(1/Sqrt[2])}},
{4,"T2"}->{{0,Sqrt[(7/16)],0,-Sqrt[(1/16)],0,-Sqrt[(1/16)],0,Sqrt[(7/16)],0},{0,-Sqrt[(7/16)],0,-Sqrt[(1/16)],0,Sqrt[(1/16)],0,Sqrt[(7/16)],0},{0,0,1/Sqrt[2],0,0,0,-(1/Sqrt[2]),0,0}},
{4,"E"}->{{Sqrt[(7/24)],0,0,0,-Sqrt[(5/12)],0,0,0,Sqrt[(7/24)]},{0,0,1/Sqrt[2],0,0,0,1/Sqrt[2],0,0}},
{1/2,"G1"}->{{1,0},{0,1}},
{3/2,"H"}->{{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}},
{5/2,"H"}->{{0,Sqrt[1/6],0,0,0,Sqrt[5/6]},{0,0,-1,0,0,0},{0,0,0,1,0,0},{-Sqrt[(5/6)],0,0,0,-Sqrt[(1/6)],0}},
{5/2,"G2"}->{{Sqrt[1/6],0,0,0,-Sqrt[(5/6)],0},{0,-Sqrt[(5/6)],0,0,0,Sqrt[1/6]}}
];


(* Subduction for little groups, used in one-hadron operator constructions *)
subductionLittle[group_,rep_,r_,\[Eta]tilde_,\[Lambda]_]:=Module[{S,indices},
indices={group,rep,r,Abs[\[Lambda]]};
If[MemberQ[{{"C4v","A1",1,0},{"C2v","A1",1,0},{"C3v","A1",1,0}},indices] && \[Eta]tilde===1,S=1,
If[MemberQ[{{"C4v","A2",1,0},{"C2v","A2",1,0},{"C3v","A2",1,0}},indices] && \[Eta]tilde===-1,S=1,
If[MemberQ[{{"C4v","E2",1,1},{"C4v","B1",1,2},{"C4v","E2",1,3},{"C4v","A1",1,4},{"C2v","B1",1,1},{"C2v","A1",1,2},{"C2v","B1",1,3},{"C2v","A1",1,4},{"C3v","E2",1,1},{"C3v","A2",1,3},{"C3v","E2",2,4}},indices],S=(KroneckerDelta[Sign[\[Lambda]],1]+\[Eta]tilde KroneckerDelta[Sign[\[Lambda]],-1])/Sqrt[2],
If[MemberQ[{{"C4v","E2",2,1},{"C4v","B2",1,2},{"C4v","A2",1,4},{"C2v","B2",1,1},{"C2v","A2",1,2},{"C2v","B2",1,3},{"C2v","A2",1,4},{"C3v","E2",2,1},{"C3v","E2",1,2},{"C3v","A1",1,3},{"C3v","E2",1,4}},indices],S=(KroneckerDelta[Sign[\[Lambda]],1]-\[Eta]tilde KroneckerDelta[Sign[\[Lambda]],-1])/Sqrt[2],
If[MemberQ[{{"C4v","E2",2,3}},indices],S=(-KroneckerDelta[Sign[\[Lambda]],1]+\[Eta]tilde KroneckerDelta[Sign[\[Lambda]],-1])/Sqrt[2],
If[MemberQ[{{"C3v","E2",2,2}},indices],S=(-KroneckerDelta[Sign[\[Lambda]],1]-\[Eta]tilde KroneckerDelta[Sign[\[Lambda]],-1])/Sqrt[2],
S=0;(*Print["Wrong subduction"]*)]]]]]];
Return[S];
];


(* Spin-J content from characters, independent of the finite coefficient tables above. *)
(* Integer J uses the single cover; half-integer J uses the double cover, whose spinorial irreps (chi(-1)=-dim) are listed here. *)
subductionIrrepDimensions=<|"Oh"-><|"A1"->1,"A2"->1,"E"->2,"T1"->3,"T2"->3|>,"C4v"-><|"A1"->1,"A2"->1,"B1"->1,"B2"->1,"E2"->2|>,"C2v"-><|"A1"->1,"A2"->1,"B1"->1,"B2"->1|>,"C3v"-><|"A1"->1,"A2"->1,"E2"->2|>,"C2nm0"-><|"A"->1,"B"->1|>,"C2nnm"-><|"A"->1,"B"->1|>,"C1"-><|"A"->1|>,
"OhD"-><|"G1"->2,"G2"->2,"H"->4|>,"C4vD"-><|"G1"->2,"G2"->2|>,"C2vD"-><|"G1"->2|>,"C3vD"-><|"G1"->2,"K1"->1,"K2"->1|>,"C2nm0D"-><|"K1"->1,"K2"->1|>,"C2nnmD"-><|"K1"->1,"K2"->1|>,"C1D"-><|"K"->1|>|>;

(* Cached because the double-cover irreps are built from symbolic MatrixExp. *)
subductionCharacter[group_,rep_,inv_,i_]:=subductionCharacter[group,rep,inv,i]=Simplify[Total[Table[Representation[group,rep,inv,i,r,r],{r,subductionIrrepDimensions[group][rep]}]]];

SubductionMultiplicity[ptot_,rep_,J_,parity_]/;IntegerQ[2J]&&J>=0:=Module[{group,groupO,repO=rep,eta,repeta=1,elements,chi,n=0},
group=MomToGroup[ptot,If[IntegerQ[J],0,1]];groupO=If[IntegerQ[J],Oh,OhD];eta=parparity[parity];
If[MemberQ[{"Oh","OhD"},group],repO=StringDrop[rep,-1];repeta=parparity[StringTake[rep,-1]]];
If[!KeyExistsQ[subductionIrrepDimensions[group],repO],Throw["No irrep "<>rep<>" of "<>group<>" for J="<>ToString[J,InputForm]<>"."]];
elements=Gele[group];
(* Spin-J rotation character Sum_m cos(m omega); for the double cover omega is defined mod 4\[Pi], so elements 25-48 carry (-1)^(2J). *)
Do[chi=subductionCharacter[group,repO,inv,i];If[MemberQ[{"Oh","OhD"},group],chi*=repeta^inv];n+=Conjugate[chi] eta^inv Total[Cos[Range[-J,J] groupO["\[Omega]"][[i]]]],{inv,0,1},{i,elements[If[inv===0,"+","-"]]}];
Return[FullSimplify[n/Total[Length/@Values[elements]]]];
];

SubductionTable[ptot_,Jmax_]/;IntegerQ[2Jmax]&&Jmax>=0:=Module[{group,reps,result,n},
group=MomToGroup[ptot,If[IntegerQ[Jmax],0,1]];reps=Keys[subductionIrrepDimensions[group]];
If[MemberQ[{"Oh","OhD"},group],reps=Flatten[Table[rep<>parity,{rep,reps},{parity,{"+","-"}}]]];
result=AssociationMap[{}&,reps];
Do[n=SubductionMultiplicity[ptot,rep,J,parity];If[n>0,AssociateTo[result,rep->Append[result[rep],{J,parity,n}]]],{rep,reps},{J,Mod[Jmax,1],Jmax},{parity,{"+","-"}}];
Return[result];
];


End[];

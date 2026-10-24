// Editable narrative text; charts have PNG display copies and separate PDF/SVG sources.
// Build: npm install pptxgenjs && node presentation/build_deck.js
const pptxgen = require('pptxgenjs');
const path = require('path');
const fs = require('fs');
const ROOT=path.resolve(__dirname,'..');
const pptx=new pptxgen();
pptx.layout='LAYOUT_WIDE';
pptx.author='Samuil Vladimirov Petkov';
pptx.subject='Harju project: research explorations and mechanism-discriminating predictions';
pptx.title='The replication fork as a moving probe of chromosome mechanics';
pptx.company='ENS–PSL · M2 ICFP';
pptx.lang='en-GB';
pptx.theme={headFontFace:'Arial',bodyFontFace:'Arial',lang:'en-GB'};
const C={ink:'182733',muted:'58636B',blue:'0072B2',orange:'E69F00',green:'009E73',red:'D55E00',purple:'CC79A7',line:'E5EAEE',pale:'F3F7F9',white:'FFFFFF'};
const timings=[60,70,85,90,80,60,35];
let transcript=[];
function txt(s,text,x,y,w,h,size=20,opts={}){
 s.addText(text,{x,y,w,h,fontFace:'Arial',fontSize:size,color:C.ink,margin:0,breakLine:false,
  valign:'top',paraSpaceAfterPt:9,fit:'shrink',...opts});
}
function base(title,kicker,num){
 const s=pptx.addSlide();s.background={color:C.white};
 s.addShape(pptx.ShapeType.rect,{x:.45,y:.36,w:.07,h:.57,line:{color:C.blue},fill:{color:C.blue}});
 txt(s,kicker.toUpperCase(),.65,.32,11.5,.23,10,{bold:true,color:C.blue,charSpacing:1.3});
 txt(s,title,.65,.71,12,.7,27,{bold:true});
 s.addShape(pptx.ShapeType.line,{x:.65,y:7.07,w:12.03,h:0,line:{color:C.line,width:.7}});
 txt(s,'Samuil Vladimirov Petkov  ·  Advanced Biophysics  ·  24 October 2026',.65,7.18,8.8,.17,9,{color:C.muted});
 txt(s,num<=7?`${num} / 7  ·  ${timings[num-1]} s`:`BACKUP ${num-7}`,10.4,7.16,2.25,.2,10,{align:'right',color:C.muted});
 return s;
}
function chart(s,name){
 s.addImage({path:path.join(ROOT,'figures',name+'.png'),x:.23,y:1.40,w:9.00,h:5.625,altText:name.replaceAll('_',' ')});
}
function sidebar(s,tag,headline,body,bottom){
 s.addShape(pptx.ShapeType.rect,{x:9.7,y:1.66,w:2.98,h:4.92,line:{color:C.pale},fill:{color:C.pale}});
 txt(s,tag.toUpperCase(),9.95,1.91,2.48,.28,10,{bold:true,color:C.blue,charSpacing:1});
 txt(s,headline,9.95,2.37,2.48,1.40,23,{bold:true});
 txt(s,body,9.95,3.97,2.48,1.53,17);
 if(bottom)txt(s,bottom,9.95,5.72,2.48,.62,12,{color:C.muted});
}
function notes(s,num,text){s.addNotes(text);if(num<=7)transcript.push(`## Slide ${num} — ${timings[num-1]} seconds\n\n${text}\n`);}
let s=base('The fork leaves a local structural wake','Harju et al. · the source paper in one minute',1);
s.addImage({path:path.join(ROOT,'figures/source_harju_fig4A.png'),x:.8,y:1.63,w:5.20,h:3.78,altText:'Harju Fig 4A: inferred extension behind and compaction ahead of replication forks'});
txt(s,'Hi-C + origin microscopy\n→ Maximum-entropy ensembles',6.65,1.7,5.85,1.0,25,{bold:true});
txt(s,'Independent tagged-locus microscopy tests the inferred organization.',6.65,2.95,5.75,.85,20);
txt(s,'Global organization: origin pulling + loop extrusion.\nLocal fork response: a remaining mechanistic question.',6.65,4.04,5.65,1.30,20);
txt(s,'What can this moving perturbation tell us about chromosome mechanics?',.8,5.76,11.5,.75,27,{bold:true,color:C.blue});
txt(s,'Source: Harju et al., Fig. 4A, supplied 8 April 2025 version. DOI 10.1101/2025.04.03.647011 · CC BY 4.0 · crop only.',.8,6.66,11.7,.24,9,{color:C.muted});
notes(s,1,`Harju and colleagues combine time-course Hi-C with origin-separation microscopy to infer distributions of partially replicated chromosome configurations. A key strength is that they account for contacts within and between chromosome copies, rather than converting every contact count into a distance. Independent tagged-locus microscopy tests the resulting organization. Origin pulling and loop extrusion explain important global features, but not the inferred extension behind replication forks and compaction ahead. The authors suggest NAP eviction and recovery behind the fork and supercoiling ahead. Their final polymer implementation represents local effects through spring changes, not explicit NAP and DNA-topology dynamics. Our question is therefore not simply whether another model can fit the profile. It is what the moving perturbation can reveal about the mechanism. Source: Harju main Figs. 1–5; SI sections 5 and 7.`);

s=base('Use fork speed to distinguish recovery from transport','Result 1 · analytical reduced models',2);chart(s,'speed_discrimination');
sidebar(s,'Fixed parameters','Two different length scales','Recovery behind grows with speed.\n\nThe ahead-load length shrinks.','Not the two tails of one physical field.');
notes(s,2,`For a local perturbation that relaxes exponentially after the fork passes, distance behind the fork is speed times age. Its wake length is therefore speed times the relaxation time. Harju already uses this relation, so this equation alone is not our contribution. Compare it with a separate effective load that diffuses and is removed. In the moving frame, its steady ahead profile solves D s double-prime plus v s prime minus kappa s equals zero. The decaying root gives the second length shown in the report. Holding transport, removal and recovery parameters fixed, one length increases with speed while the other decreases. This is useful because it suggests an intervention that distinguishes mechanisms, rather than a more flexible fit. The two curves refer to different physical fields, and a biological intervention could change multiple parameters. Those conditions must be checked.`);

s=base('The coupled pilot preserves the ahead-speed signature','Result 1 · numerical control and refinement',3);chart(s,'coupled_speed_dependence');
sidebar(s,'Full feedback','65 → 50 → 33 kb','For speeds of\n13 → 26 → 52 kb/min.\n\nGrid refinement changes each fitted length by <0.81%.','Illustrative load calculations; not a fit to chromosome geometry.');
notes(s,3,`We then asked whether the simple trend survives in the existing coupled NAP model. Free protein is globally mixed and explicitly conserved except for declared supply. The fork doubles binding capacity and evicts proteins; load changes binding affinity, and occupancy enhances load removal. We compared three speeds at the same replicated genomic length, 1,053 kilobases, not at the same elapsed time. Injection is proportional to speed, so the load injected per replicated kilobase stays constant. An exponential fit between 25 and 200 kilobases ahead gives decay lengths of approximately 65, 50 and 33 kilobases. Refining both space and time changes each by less than 0.81 percent. Removing feedback broadens the profile but retains this trend. These are fits to simulated load. The paper's 50–100 kilobase averaging interval is not a measured exponential decay length, so matching those numbers would not validate our model.`);

s=base('A binding model needs a mechanical interpretation','Result 2 · direct sampling of mean end-to-end distance',4);chart(s,'mechanical_scale_dependence');
sidebar(s,'Free-chain control','Shorter locally.\nMore extended at larger scales.','Stiffness increase competes with contour shortening.\n\nWe sample mean distance, not RMS distance.','10% shortening is hypothetical. Confinement and bridges are absent.');
notes(s,4,`The crucial missing step is converting occupancy into geometry. A NAP can alter contour length, stiffness, bridging or topology, so more binding does not automatically mean more compaction. As a controlled example, we sampled 16,000 paired persistent chains and measured the mean end-to-end distance itself. We increased persistence length from 40 to 70 nanometres and assumed 10 percent contour shortening. The stiffness range is motivated by the 2026 GapR single-molecule study; the shortening percentage is deliberately hypothetical. Short segments become shorter, whereas long segments become more extended. This follows from the limiting ratios: q for a nearly straight segment, and square root of p q for a long Gaussian segment. The sampled curve checks the crossover without replacing mean distance by root-mean-square distance. This is not a chromosome prediction: confinement, bridges, excluded volume, tension and torsion are absent. It demonstrates that occupancy alone does not fix the sign of the structural response.`);

s=base('The desired geometric pattern is not yet identified','Bridge between the two results · a controlled limitation',5);chart(s,'mechanical_sign_sensitivity');
sidebar(s,'Same kinetics','Changing only the readout can change both signs.','The green interval gives compression ahead and extension behind.\n\nIt is not a calibrated biological parameter region.','Constrain mechanics before adding freely fitted gains.');
notes(s,5,`In the spatial pilot we have a declared mechanical response filter, driven by occupancy deficit and load. If the kinetic trajectories are held fixed and only the load-to-occupancy gain ratio changes, the same dynamics can extend both sides, give opposite signs, or compact both sides. The highlighted interval gives the pattern that motivated the project. But identifying such an interval is not the same as explaining the biological pattern, because these gains have not been independently calibrated. The feedback is also not simply an additional compaction effect: binding promotes stress removal, which can oppose its direct contribution. The appropriate next step is therefore a mechanical calibration or a controlled segment simulation, followed by a held-out scale or condition. We should not change independent gains for every profile and then call the agreement a mechanistic prediction.`);

s=base('Choose an observation that separates the alternatives','Discriminating measurements · not another unconstrained fit',6);chart(s,'two_clock_identifiability');
sidebar(s,'Two-clock example','Measure occupancy and geometry together.','An exact rate-label symmetry can leave the entire geometric curve unchanged.','A controlled speed change is a second, complementary test.');
notes(s,6,`The model also guides what data would be informative. A two-stage response combines occupancy recovery and mechanical relaxation. With unknown coupling amplitude, exchanging the two timescales and rescaling the amplitude leaves the complete geometric curve unchanged. More geometric time points alone cannot break that exact symmetry under this model. A measurement of occupancy recovery labels the binding process. Joint occupancy and local geometry would therefore be more informative than merely fitting an additional exponential. A controlled fork-speed change provides a complementary spatial test, provided the other parameters are monitored. For comparison with the existing paper, the first useful input is the authors' processed HDF5. Configuration samples would be required for a new ensemble robustness analysis. Neither comparison has been silently replaced by synthetic measurements here.`);

s=base('Mechanistic discrimination, not a better-looking fit','Take-home conclusions',7);
txt(s,'1',.8,1.70,.65,.6,38,{color:C.blue,bold:true});txt(s,'Speed can discriminate response mechanisms.',1.65,1.72,10.6,.70,29,{bold:true});
txt(s,'2',.8,2.90,.65,.6,38,{color:C.green,bold:true});txt(s,'Occupancy does not determine geometric sign.',1.65,2.92,10.6,.70,29,{bold:true});
s.addShape(pptx.ShapeType.rect,{x:.8,y:4.23,w:11.65,h:1.5,line:{color:C.pale},fill:{color:C.pale}});
txt(s,'Next comparison',1.05,4.45,3,.4,16,{color:C.blue,bold:true});
txt(s,'Constrain the mechanical readout, then test an uncalibrated scale or condition.',1.05,5.0,10.95,.60,22);
txt(s,'Completed: reduced-model calculations and numerical controls.\nNot claimed: a quantitative fit or unique biological mechanism.',.8,6.07,11.8,.55,16,{color:C.muted});
notes(s,7,`The two main results are conditional but informative. Fork-speed dependence can distinguish recovery from transport and removal, and the coupled pilot preserves the ahead-load trend. Independently, binding-induced stiffness and contour changes can reverse the geometric sign with scale. Together these explain why a binding model needs a measured or derived mechanical readout before it can explain the chromosome response. The next comparison should constrain that readout and test an uncalibrated scale or condition. We have not yet fitted the Harju profiles or identified a unique biological mechanism.`);

s=base('Paper audit: strong structural inference, open causal mechanism','Backup · source scope and strengths',8);
const xs=[.8,6.9], heads=['Strengths','Limits to interpretation'], colors=[C.green,C.red];
const texts=[['Explicit cis/trans contact accounting','Independent microscopy validation','Constraint and mechanism ablations'],['Time-point ensembles are not trajectories','Local spring changes are phenomenological','Sparse relaxation fits and model dependence']];
for(let k=0;k<2;k++){txt(s,heads[k],xs[k],1.75,5.5,.6,27,{bold:true,color:colors[k]});texts[k].forEach((t,i)=>txt(s,t,xs[k],2.65+i*1.05,5.35,.82,23));}
txt(s,'Sources: Harju main Model, Figs. 2–5; SI sections 5, 6.1, 7.1–7.4. Supplied main text dated 8 April 2025.',.8,6.60,11.8,.3,12,{color:C.muted});
s.addNotes('Do not treat MaxEnt uniqueness on its chosen phase space as uniqueness of all measurement-compatible distributions. The SI explicitly reports excluded growing-exponential fits. Their existence motivates uncertainty analysis, not accusations of misconduct.');

s=base('Conservation and declared model assumptions','Backup · bookkeeping before interpretation',9);
txt(s,'Protein budget',.8,1.75,4,.4,18,{color:C.blue,bold:true});txt(s,'N = Vc + Σ Bᵢ',.8,2.35,5.5,.75,33,{bold:true});
txt(s,'Replication doubles sites, not proteins:\nSᵢ⁺ = 2Sᵢ⁻\nBᵢ⁺ = (1 − ε)Bᵢ⁻',.8,3.50,5.7,1.75,25);
txt(s,'Explicit assumptions',7.0,1.75,5,.4,18,{color:C.blue,bold:true});txt(s,'Globally mixed free pool\nEffective load, not linking number\nLoad cleared at fork passage\nUncalibrated geometric filter',7.0,2.5,5.3,3.2,23);
txt(s,'Six unit tests passed again: independent reaction ODE, budgets, site bounds, symmetry, load length and mechanical linearity.',.8,6.10,11.8,.6,17,{color:C.muted});

s=base('Negative feedback can create a non-monotonic readout','Backup · local fixed-point analysis',10);chart(s,'feedback_dose_response');
sidebar(s,'Exact local result','One stable steady state.\nNo periodic orbit.','The assumed compaction readout can still have a minimum.','Statement applies to the specified local two-variable model.');
s.addNotes('At equilibrium s=j/(k0+kG theta). Substituting into the binding equation gives a strictly decreasing function with opposite endpoint signs. The Jacobian has negative trace and positive determinant; divergence is negative. This does not rule out delays or spatial effects.');

s=base('Positive excess is not absolute supercoiling','Backup · signed-topology counterexample',11);chart(s,'signed_topology');
sidebar(s,'Toy law','ΔC ∝ δ(2σ₀ + δ)','For σ₀ < 0, a small positive increment can reduce compaction.','Not a chromosome constitutive law; tests a logical implication.');

s=base('The segregation sign depends on the missing physics','Backup · fixed-end Gaussian-chain control',12);chart(s,'sister_separation_control');
sidebar(s,'Counterexample','Softening can separate conditional means.','The paper’s whole-chromosome example gives the opposite sign.','Ask which ingredient changes the sign; do not claim a contradiction.');

s=base('A selected ensemble is not complete identifiability','Backup · a finite-state inference control',13);chart(s,'inference_constraint_example');
sidebar(s,'Exact toy range','Same contact probability.\nDifferent geometry.','Sampled chromosome configurations are needed to apply a constrained-covariance diagnostic.','The toy range is not an uncertainty estimate for Harju.');

s=base('Data and claim boundaries','Backup · what is completed and what needs input',14);
txt(s,'Completed',.8,1.70,5.4,.5,26,{bold:true,color:C.green});txt(s,'Analytical scaling and identifiability\nCoupled-model controls and speed sweep\n16,000-chain mechanical control\nRefinement and reproducible figures',.8,2.5,5.45,3.2,23);
txt(s,'Not yet completed',7.0,1.70,5.5,.5,26,{bold:true,color:C.red});txt(s,'Fit to Harju’s inferred profiles\nFull chromosome topology dynamics\nNew configuration-ensemble bounds\nExperimental parameter calibration',7.0,2.5,5.45,3.2,23);
txt(s,'First input: Full_MaxEnt_correct_oridist_fast.h5 (processed means). Sampled configurations are needed for new ensemble diagnostics.',.8,6.07,11.65,.62,17,{color:C.muted});

s=base('Sources and figure provenance','Backup · references',15);
const refs=[
 'Harju et al.  Supplied main text (8 April 2025) and supplementary information.\nDOI 10.1101/2025.04.03.647011. Fig. 4A on slide 1 is cropped, otherwise unchanged; CC BY 4.0.',
 'Wei et al.  GapR stiffens AT-rich and overtwisted DNA…  NAR 54, gkag729 (2026).\nDOI 10.1093/nar/gkag729. External motivation; our 10% shortening is hypothetical.',
 'Arias-Cartin et al.  Replication–eviction model.  EMBO J. 36 (2017).\nDOI 10.15252/embj.201695513. Additional experimental reading.',
 'Guo et al.  GapR binding and type II topoisomerases.  Cell 175 (2018).\nDOI 10.1016/j.cell.2018.08.029. Additional experimental reading.',
 'Project source: SamPetkov/AdvBiophysProject. All other numerical figures are project calculations.\nColours: Okabe–Ito, with redundant line styles and markers. No biological fit is claimed.'
];refs.forEach((t,i)=>txt(s,t,.8,1.65+i*.97,11.7,.80,16));

fs.writeFileSync(path.join(__dirname,'SPEAKER_NOTES.md'),'# Eight-minute presentation\n\nSeven main slides; 480 seconds total. Eight backup slides follow.\n\n'+transcript.join('\n'));
pptx.writeFile({fileName:path.join(__dirname,'Harju_8min_Presentation.pptx')});

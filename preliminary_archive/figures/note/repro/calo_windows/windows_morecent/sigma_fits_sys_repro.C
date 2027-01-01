#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fits_sys()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:35 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-19.36,0.48125,103.84,0.60625);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t Graph0_fx3001[40] = { 1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33,
   35, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65,
   67, 69, 71, 73, 75, 77, 79 };
   Double_t Graph0_fy3001[40] = { 0.5658039, 0.5665292, 0.5680281, 0.5695077, 0.5711061, 0.5725526, 0.5734963, 0.5747468, 0.5747337, 0.5752374, 0.5749289, 0.5743772, 0.5737209, 0.5729405, 0.5718901, 0.5706078, 0.5685777,
   0.5672252, 0.5653828, 0.5639465, 0.5612822, 0.559219, 0.5573405, 0.5549514, 0.5527219, 0.5505335, 0.5478911, 0.5457526, 0.5431969, 0.5408633, 0.5388954, 0.536448, 0.5341967,
   0.5323541, 0.5303783, 0.5278835, 0.5259938, 0.5241762, 0.5226742, 0.5211488 };
   Double_t Graph0_felx3001[40] = { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
   1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
   1, 1, 1, 1, 1, 1, 1 };
   Double_t Graph0_fely3001[40] = { -0.002921152, -0.002869788, -0.002804249, -0.00264624, -0.002433833, -0.002242199, -0.00219209, -0.002066212, -0.002004776, -0.001978487, -0.001951519, -0.001890555, -0.001931346, -0.00197407, -0.002067054, -0.002178465, -0.002356295,
   -0.002481937, -0.002709974, -0.002715124, -0.003048087, -0.003195077, -0.003339548, -0.003469121, -0.00371334, -0.003904186, -0.004119074, -0.004463618, -0.004457415, -0.004675988, -0.004608674, -0.004816683, -0.004851362,
   -0.00493331, -0.004930934, -0.004879926, -0.005042666, -0.004782167, -0.004678679, -0.004603893 };
   Double_t Graph0_fehx3001[40] = { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
   1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
   1, 1, 1, 1, 1, 1, 1 };
   Double_t Graph0_fehy3001[40] = { -0.002921152, -0.002869788, -0.002804249, -0.00264624, -0.002433833, -0.002242199, -0.00219209, -0.002066212, -0.002004776, -0.001978487, -0.001951519, -0.001890555, -0.001931346, -0.00197407, -0.002067054, -0.002178465, -0.002356295,
   -0.002481937, -0.002709974, -0.002715124, -0.003048087, -0.003195077, -0.003339548, -0.003469121, -0.00371334, -0.003904186, -0.004119074, -0.004463618, -0.004457415, -0.004675988, -0.004608674, -0.004816683, -0.004851362,
   -0.00493331, -0.004930934, -0.004879926, -0.005042666, -0.004782167, -0.004678679, -0.004603893 };
   TGraphAsymmErrors *grae = new TGraphAsymmErrors(40,Graph0_fx3001,Graph0_fy3001,Graph0_felx3001,Graph0_fehx3001,Graph0_fely3001,Graph0_fehy3001);
   grae->SetName("Graph0");
   grae->SetTitle("Graph");

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#6666cc");
   grae->SetFillColor(ci);
   grae->SetFillStyle(3001);
   grae->SetMarkerStyle(20);
   grae->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph03001 = new TH1F("Graph_Graph03001","Graph",100,0,88);
   Graph_Graph03001->SetMinimum(0.5);
   Graph_Graph03001->SetMaximum(0.6);
   Graph_Graph03001->SetDirectory(nullptr);
   Graph_Graph03001->SetStats(0);
   Graph_Graph03001->SetLineWidth(2);
   Graph_Graph03001->SetMarkerStyle(20);
   Graph_Graph03001->SetMarkerSize(1.2);
   Graph_Graph03001->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph03001->GetXaxis()->SetRange(0,97);
   Graph_Graph03001->GetXaxis()->SetNdivisions(505);
   Graph_Graph03001->GetXaxis()->SetLabelFont(42);
   Graph_Graph03001->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph03001->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph03001->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph03001->GetXaxis()->SetTitleFont(42);
   Graph_Graph03001->GetYaxis()->SetTitle("k_{fit}");
   Graph_Graph03001->GetYaxis()->SetNdivisions(505);
   Graph_Graph03001->GetYaxis()->SetLabelFont(42);
   Graph_Graph03001->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph03001->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph03001->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph03001->GetYaxis()->SetTitleFont(42);
   Graph_Graph03001->GetZaxis()->SetLabelFont(42);
   Graph_Graph03001->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph03001->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph03001->GetZaxis()->SetTitleOffset(1);
   Graph_Graph03001->GetZaxis()->SetTitleFont(42);
   grae->SetHistogram(Graph_Graph03001);
   
   grae->Draw("ap2");
   
   Double_t Graph1_fx1162[40] = { 1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33,
   35, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65,
   67, 69, 71, 73, 75, 77, 79 };
   Double_t Graph1_fy1162[40] = { 0.5658039, 0.5665292, 0.5680281, 0.5695077, 0.5711061, 0.5725526, 0.5734963, 0.5747468, 0.5747337, 0.5752374, 0.5749289, 0.5743772, 0.5737209, 0.5729405, 0.5718901, 0.5706078, 0.5685777,
   0.5672252, 0.5653828, 0.5639465, 0.5612822, 0.559219, 0.5573405, 0.5549514, 0.5527219, 0.5505335, 0.5478911, 0.5457526, 0.5431969, 0.5408633, 0.5388954, 0.536448, 0.5341967,
   0.5323541, 0.5303783, 0.5278835, 0.5259938, 0.5241762, 0.5226742, 0.5211488 };
   Double_t Graph1_fex1162[40] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph1_fey1162[40] = { 0.0001373364, 0.0001012845, 0.0001039389, 0.0001075932, 0.0001095762, 0.000112466, 0.0001157453, 0.0001177314, 0.0001197282, 0.0001224677, 0.0001256604, 0.0001277615, 0.0001301775, 0.0001330049, 0.0001340671, 0.0001363718, 0.0001372124,
   0.0001402844, 0.0001425153, 0.000143668, 0.0001444814, 0.0001468334, 0.0001486726, 0.0001501382, 0.0001517683, 0.0001528532, 0.0001532804, 0.0001538388, 0.0001550923, 0.0001559411, 0.0001559381, 0.0001555112, 0.000155358,
   0.000155183, 0.0001537162, 0.0001513052, 0.0001493602, 0.0001467709, 0.0001444, 0.0001386462 };
   TGraphErrors *gre = new TGraphErrors(40,Graph1_fx1162,Graph1_fy1162,Graph1_fex1162,Graph1_fey1162);
   gre->SetName("Graph1");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_Graph11162 = new TH1F("Graph_Graph11162","Graph",100,0,86.8);
   Graph_Graph11162->SetMinimum(0.5);
   Graph_Graph11162->SetMaximum(0.6);
   Graph_Graph11162->SetDirectory(nullptr);
   Graph_Graph11162->SetStats(0);
   Graph_Graph11162->SetLineWidth(2);
   Graph_Graph11162->SetMarkerStyle(20);
   Graph_Graph11162->SetMarkerSize(1.2);
   Graph_Graph11162->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph11162->GetXaxis()->SetRange(0,98);
   Graph_Graph11162->GetXaxis()->SetNdivisions(505);
   Graph_Graph11162->GetXaxis()->SetLabelFont(42);
   Graph_Graph11162->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph11162->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph11162->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph11162->GetXaxis()->SetTitleFont(42);
   Graph_Graph11162->GetYaxis()->SetTitle("k_{fit}");
   Graph_Graph11162->GetYaxis()->SetNdivisions(505);
   Graph_Graph11162->GetYaxis()->SetLabelFont(42);
   Graph_Graph11162->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph11162->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph11162->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph11162->GetYaxis()->SetTitleFont(42);
   Graph_Graph11162->GetZaxis()->SetLabelFont(42);
   Graph_Graph11162->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph11162->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph11162->GetZaxis()->SetTitleOffset(1);
   Graph_Graph11162->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph11162);
   
   gre->Draw("pe");
   TLatex *   tex = new TLatex(0.19,0.25,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.19,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

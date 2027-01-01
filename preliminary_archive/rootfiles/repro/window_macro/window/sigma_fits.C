#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fits()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:35 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-19.282,0.48125,103.478,0.60625);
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
   
   Double_t Graph0_fx1161[40] = { 1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33,
   35, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65,
   67, 69, 71, 73, 75, 77, 79 };
   Double_t Graph0_fy1161[40] = { 0.5658039, 0.5665292, 0.5680281, 0.5695077, 0.5711061, 0.5725526, 0.5734963, 0.5747468, 0.5747337, 0.5752374, 0.5749289, 0.5743772, 0.5737209, 0.5729405, 0.57189, 0.5706078, 0.5685777,
   0.5672252, 0.5653828, 0.5639465, 0.5612822, 0.559219, 0.5573405, 0.5549514, 0.5527219, 0.5505334, 0.5478911, 0.5457526, 0.5431969, 0.5408633, 0.5388954, 0.536448, 0.5341967,
   0.5323541, 0.5303783, 0.5278835, 0.5259938, 0.5241762, 0.5226742, 0.5211488 };
   Double_t Graph0_fex1161[40] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
   0, 0, 0, 0, 0, 0, 0 };
   Double_t Graph0_fey1161[40] = { 0.0001373363, 0.0001012844, 0.0001039387, 0.0001075933, 0.0001095763, 0.000112466, 0.0001157454, 0.0001177316, 0.000119728, 0.0001224674, 0.0001256603, 0.0001277622, 0.0001301774, 0.0001330042, 0.0001340671, 0.0001363722, 0.0001372122,
   0.000140284, 0.0001425151, 0.0001436678, 0.0001444808, 0.0001468332, 0.0001486729, 0.0001501384, 0.0001517691, 0.0001528533, 0.00015328, 0.0001538387, 0.0001550928, 0.0001559403, 0.0001559385, 0.0001555113, 0.0001553578,
   0.0001551832, 0.0001537164, 0.0001513058, 0.0001493603, 0.0001467711, 0.0001443999, 0.000138646 };
   TGraphErrors *gre = new TGraphErrors(40,Graph0_fx1161,Graph0_fy1161,Graph0_fex1161,Graph0_fey1161);
   gre->SetName("Graph0");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_Graph01161 = new TH1F("Graph_Graph01161","Graph",100,0,86.8);
   Graph_Graph01161->SetMinimum(0.5);
   Graph_Graph01161->SetMaximum(0.6);
   Graph_Graph01161->SetDirectory(nullptr);
   Graph_Graph01161->SetStats(0);
   Graph_Graph01161->SetLineWidth(2);
   Graph_Graph01161->SetMarkerStyle(20);
   Graph_Graph01161->SetMarkerSize(1.2);
   Graph_Graph01161->GetXaxis()->SetTitle("Centrality [%]");
   Graph_Graph01161->GetXaxis()->SetRange(0,98);
   Graph_Graph01161->GetXaxis()->SetNdivisions(505);
   Graph_Graph01161->GetXaxis()->SetLabelFont(42);
   Graph_Graph01161->GetXaxis()->SetLabelSize(0.05);
   Graph_Graph01161->GetXaxis()->SetTitleSize(0.05);
   Graph_Graph01161->GetXaxis()->SetTitleOffset(1.4);
   Graph_Graph01161->GetXaxis()->SetTitleFont(42);
   Graph_Graph01161->GetYaxis()->SetTitle("k_{fit}");
   Graph_Graph01161->GetYaxis()->SetNdivisions(505);
   Graph_Graph01161->GetYaxis()->SetLabelFont(42);
   Graph_Graph01161->GetYaxis()->SetLabelSize(0.05);
   Graph_Graph01161->GetYaxis()->SetTitleSize(0.05);
   Graph_Graph01161->GetYaxis()->SetTitleOffset(1.4);
   Graph_Graph01161->GetYaxis()->SetTitleFont(42);
   Graph_Graph01161->GetZaxis()->SetLabelFont(42);
   Graph_Graph01161->GetZaxis()->SetLabelSize(0.05);
   Graph_Graph01161->GetZaxis()->SetTitleSize(0.05);
   Graph_Graph01161->GetZaxis()->SetTitleOffset(1);
   Graph_Graph01161->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_Graph01161);
   
   gre->Draw("aprx");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.79,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

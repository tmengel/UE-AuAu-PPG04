#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1113808,225.6143,6311586);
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
   
   Double_t g_avg_et2_cent4_fx1125[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent4_fy1125[8] = { 1170.44, 13193.98, 195462, 997983.5, 2760035, 5400288, 8414235, 4953908 };
   Double_t g_avg_et2_cent4_fex1125[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent4_fey1125[8] = { 1.301281, 16.45022, 255.288, 1333.903, 3744.057, 7423.605, 11675.66, 6944.238 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent4_fx1125,g_avg_et2_cent4_fy1125,g_avg_et2_cent4_fex1125,g_avg_et2_cent4_fey1125);
   gre->SetName("g_avg_et2_cent4");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent41125 = new TH1F("Graph_g_avg_et2_cent41125","Graph",100,0,185.8);
   Graph_g_avg_et2_cent41125->SetMinimum(1);
   Graph_g_avg_et2_cent41125->SetMaximum(5940316);
   Graph_g_avg_et2_cent41125->SetDirectory(nullptr);
   Graph_g_avg_et2_cent41125->SetStats(0);
   Graph_g_avg_et2_cent41125->SetLineWidth(2);
   Graph_g_avg_et2_cent41125->SetMarkerStyle(20);
   Graph_g_avg_et2_cent41125->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent41125->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent41125->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent41125->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent41125->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent41125->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent41125->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent41125->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent41125->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent41125->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent41125->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent41125->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent41125->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent41125->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent41125->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent41125->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent41125->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent41125->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent41125->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent41125->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent41125);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"8-10%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

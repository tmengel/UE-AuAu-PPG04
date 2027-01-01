#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent32()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-6331.434,225.6143,35884.79);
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
   
   Double_t g_avg_et2_cent32_fx1153[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent32_fy1153[8] = { 47.24459, 241.603, 2008.101, 7247.153, 17099.79, 30703.62, 45450.83, 26090.74 };
   Double_t g_avg_et2_cent32_fex1153[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent32_fey1153[8] = { 0.08369218, 0.5450246, 5.857552, 25.72645, 67.44028, 128.9754, 198.3396, 116.7819 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent32_fx1153,g_avg_et2_cent32_fy1153,g_avg_et2_cent32_fex1153,g_avg_et2_cent32_fey1153);
   gre->SetName("g_avg_et2_cent32");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent321153 = new TH1F("Graph_g_avg_et2_cent321153","Graph",100,0,185.8);
   Graph_g_avg_et2_cent321153->SetMinimum(1);
   Graph_g_avg_et2_cent321153->SetMaximum(33773.98);
   Graph_g_avg_et2_cent321153->SetDirectory(nullptr);
   Graph_g_avg_et2_cent321153->SetStats(0);
   Graph_g_avg_et2_cent321153->SetLineWidth(2);
   Graph_g_avg_et2_cent321153->SetMarkerStyle(20);
   Graph_g_avg_et2_cent321153->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent321153->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent321153->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent321153->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent321153->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent321153->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent321153->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent321153->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent321153->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent321153->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent321153->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent321153->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent321153->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent321153->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent321153->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent321153->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent321153->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent321153->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent321153->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent321153->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent321153);
   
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
      tex = new TLatex(0.19,0.75,"64-66%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

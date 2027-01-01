#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent15()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-11.79441,227.8704,66.83499);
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
   
   Double_t g_avg_et_cent15_fx1056[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent15_fy1056[8] = { 0.2955796, 1.167926, 3.479818, 8.647326, 16.07204, 25.75478, 37.7705, 48.38733 };
   Double_t g_avg_et_cent15_fex1056[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent15_fey1056[8] = { 0.0002941629, 0.001170957, 0.003519072, 0.008821909, 0.01657529, 0.02686916, 0.03965995, 0.05125067 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent15_fx1056,g_avg_et_cent15_fy1056,g_avg_et_cent15_fex1056,g_avg_et_cent15_fey1056);
   gre->SetName("g_avg_et_cent15");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent151056 = new TH1F("Graph_g_avg_et_cent151056","Graph",100,0,185.8);
   Graph_g_avg_et_cent151056->SetMinimum(0);
   Graph_g_avg_et_cent151056->SetMaximum(62.90352);
   Graph_g_avg_et_cent151056->SetDirectory(nullptr);
   Graph_g_avg_et_cent151056->SetStats(0);
   Graph_g_avg_et_cent151056->SetLineWidth(2);
   Graph_g_avg_et_cent151056->SetMarkerStyle(20);
   Graph_g_avg_et_cent151056->SetMarkerSize(1.2);
   Graph_g_avg_et_cent151056->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent151056->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent151056->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent151056->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent151056->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent151056->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent151056->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent151056->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent151056->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent151056->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent151056->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent151056->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent151056->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent151056->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent151056->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent151056->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent151056->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent151056->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent151056->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent151056->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent151056);
   
   gre->Draw("ap");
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
      tex = new TLatex(0.19,0.75,"30-32%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

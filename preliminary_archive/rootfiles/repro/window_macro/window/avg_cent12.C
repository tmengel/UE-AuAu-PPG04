#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-15.10665,227.8704,85.60436);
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
   
   Double_t g_avg_et_cent12_fx1053[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent12_fy1053[8] = { 0.3778974, 1.493397, 4.45099, 11.06465, 20.56911, 32.97616, 48.36018, 61.97601 };
   Double_t g_avg_et_cent12_fex1053[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent12_fey1053[8] = { 0.0003335639, 0.001329001, 0.003988195, 0.01000835, 0.01884352, 0.03053042, 0.04509395, 0.05831257 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent12_fx1053,g_avg_et_cent12_fy1053,g_avg_et_cent12_fex1053,g_avg_et_cent12_fey1053);
   gre->SetName("g_avg_et_cent12");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent121053 = new TH1F("Graph_g_avg_et_cent121053","Graph",100,0,185.8);
   Graph_g_avg_et_cent121053->SetMinimum(0);
   Graph_g_avg_et_cent121053->SetMaximum(80.56881);
   Graph_g_avg_et_cent121053->SetDirectory(nullptr);
   Graph_g_avg_et_cent121053->SetStats(0);
   Graph_g_avg_et_cent121053->SetLineWidth(2);
   Graph_g_avg_et_cent121053->SetMarkerStyle(20);
   Graph_g_avg_et_cent121053->SetMarkerSize(1.2);
   Graph_g_avg_et_cent121053->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent121053->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent121053->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent121053->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent121053->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent121053->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent121053->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent121053->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent121053->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent121053->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent121053->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent121053->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent121053->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent121053->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent121053->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent121053->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent121053->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent121053->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent121053->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent121053->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent121053);
   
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
      tex = new TLatex(0.19,0.75,"24-26%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

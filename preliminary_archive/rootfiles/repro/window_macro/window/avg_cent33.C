#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent33()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-1.608836,227.8704,9.116737);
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
   
   Double_t g_avg_et_cent33_fx1074[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent33_fy1074[8] = { 0.04065992, 0.1602947, 0.4762358, 1.181192, 2.192677, 3.506737, 5.146687, 6.600352 };
   Double_t g_avg_et_cent33_fex1074[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent33_fey1074[8] = { 9.633881e-05, 0.0003842983, 0.001155971, 0.002909611, 0.005493612, 0.008904466, 0.01317204, 0.01703544 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent33_fx1074,g_avg_et_cent33_fy1074,g_avg_et_cent33_fex1074,g_avg_et_cent33_fey1074);
   gre->SetName("g_avg_et_cent33");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent331074 = new TH1F("Graph_g_avg_et_cent331074","Graph",100,0,185.8);
   Graph_g_avg_et_cent331074->SetMinimum(0);
   Graph_g_avg_et_cent331074->SetMaximum(8.580458);
   Graph_g_avg_et_cent331074->SetDirectory(nullptr);
   Graph_g_avg_et_cent331074->SetStats(0);
   Graph_g_avg_et_cent331074->SetLineWidth(2);
   Graph_g_avg_et_cent331074->SetMarkerStyle(20);
   Graph_g_avg_et_cent331074->SetMarkerSize(1.2);
   Graph_g_avg_et_cent331074->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent331074->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent331074->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent331074->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent331074->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent331074->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent331074->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent331074->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent331074->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent331074->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent331074->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent331074->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent331074->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent331074->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent331074->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent331074->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent331074->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent331074->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent331074->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent331074->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent331074);
   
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
      tex = new TLatex(0.19,0.75,"66-68%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent16()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-10.82227,227.8704,61.32618);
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
   
   Double_t g_avg_et_cent16_fx1057[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent16_fy1057[8] = { 0.2712065, 1.071478, 3.192562, 7.93367, 14.74341, 23.62486, 34.64457, 44.39904 };
   Double_t g_avg_et_cent16_fex1057[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent16_fey1057[8] = { 0.0002789783, 0.001110986, 0.003340061, 0.00839287, 0.01575225, 0.02554691, 0.03767753, 0.04869742 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent16_fx1057,g_avg_et_cent16_fy1057,g_avg_et_cent16_fex1057,g_avg_et_cent16_fey1057);
   gre->SetName("g_avg_et_cent16");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent161057 = new TH1F("Graph_g_avg_et_cent161057","Graph",100,0,185.8);
   Graph_g_avg_et_cent161057->SetMinimum(0);
   Graph_g_avg_et_cent161057->SetMaximum(57.71876);
   Graph_g_avg_et_cent161057->SetDirectory(nullptr);
   Graph_g_avg_et_cent161057->SetStats(0);
   Graph_g_avg_et_cent161057->SetLineWidth(2);
   Graph_g_avg_et_cent161057->SetMarkerStyle(20);
   Graph_g_avg_et_cent161057->SetMarkerSize(1.2);
   Graph_g_avg_et_cent161057->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent161057->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent161057->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent161057->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent161057->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent161057->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent161057->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent161057->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent161057->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent161057->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent161057->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent161057->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent161057->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent161057->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent161057->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent161057->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent161057->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent161057->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent161057->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent161057->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent161057);
   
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
      tex = new TLatex(0.19,0.75,"32-34%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

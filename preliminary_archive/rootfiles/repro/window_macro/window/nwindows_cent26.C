#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent26()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9063,227.8704,3638.469);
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
   
   Double_t g_nwindows_cent26_fx1107[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent26_fy1107[8] = { 1528.32, 1451.52, 2634.231, 2250.211, 1820.118, 1390.037, 1021.391, 360.9433 };
   Double_t g_nwindows_cent26_fex1107[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent26_fey1107[8] = { 0, 0, 0.002503841, 0.008216806, 0.01236452, 0.01385511, 0.01474829, 0.005197042 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent26_fx1107,g_nwindows_cent26_fy1107,g_nwindows_cent26_fex1107,g_nwindows_cent26_fey1107);
   gre->SetName("g_nwindows_cent26");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent261107 = new TH1F("Graph_g_nwindows_cent261107","Graph",100,0,185.8);
   Graph_g_nwindows_cent261107->SetMinimum(1);
   Graph_g_nwindows_cent261107->SetMaximum(3424.5);
   Graph_g_nwindows_cent261107->SetDirectory(nullptr);
   Graph_g_nwindows_cent261107->SetStats(0);
   Graph_g_nwindows_cent261107->SetLineWidth(2);
   Graph_g_nwindows_cent261107->SetMarkerStyle(20);
   Graph_g_nwindows_cent261107->SetMarkerSize(1.2);
   Graph_g_nwindows_cent261107->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent261107->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent261107->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent261107->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent261107->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent261107->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent261107->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent261107->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent261107->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent261107->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent261107->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent261107->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent261107->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent261107->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent261107->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent261107->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent261107->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent261107->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent261107->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent261107->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent261107);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"52-54%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent31()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.907,227.8704,3638.473);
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
   
   Double_t g_nwindows_cent31_fx1112[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent31_fy1112[8] = { 1528.32, 1451.52, 2634.234, 2250.222, 1820.134, 1390.051, 1021.403, 360.9468 };
   Double_t g_nwindows_cent31_fex1112[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent31_fey1112[8] = { 0, 0, 0.002085962, 0.006448306, 0.009584647, 0.01146819, 0.01402825, 0.005431014 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent31_fx1112,g_nwindows_cent31_fy1112,g_nwindows_cent31_fex1112,g_nwindows_cent31_fey1112);
   gre->SetName("g_nwindows_cent31");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent311112 = new TH1F("Graph_g_nwindows_cent311112","Graph",100,0,185.8);
   Graph_g_nwindows_cent311112->SetMinimum(1);
   Graph_g_nwindows_cent311112->SetMaximum(3424.504);
   Graph_g_nwindows_cent311112->SetDirectory(nullptr);
   Graph_g_nwindows_cent311112->SetStats(0);
   Graph_g_nwindows_cent311112->SetLineWidth(2);
   Graph_g_nwindows_cent311112->SetMarkerStyle(20);
   Graph_g_nwindows_cent311112->SetMarkerSize(1.2);
   Graph_g_nwindows_cent311112->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent311112->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent311112->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent311112->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent311112->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent311112->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent311112->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent311112->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent311112->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent311112->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent311112->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent311112->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent311112->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent311112->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent311112->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent311112->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent311112->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent311112->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent311112->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent311112->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent311112);
   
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
      tex = new TLatex(0.55,0.75,"62-64%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

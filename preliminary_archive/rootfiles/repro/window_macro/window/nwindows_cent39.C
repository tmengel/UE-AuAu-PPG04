#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent39()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9083,227.8704,3638.48);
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
   
   Double_t g_nwindows_cent39_fx1120[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent39_fy1120[8] = { 1528.32, 1451.52, 2634.239, 2250.237, 1820.156, 1390.075, 1021.434, 360.9579 };
   Double_t g_nwindows_cent39_fex1120[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent39_fey1120[8] = { 0, 0, 0.0006934062, 0.002773624, 0.00416044, 0.004853848, 0.005547254, 0.00208022 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent39_fx1120,g_nwindows_cent39_fy1120,g_nwindows_cent39_fex1120,g_nwindows_cent39_fey1120);
   gre->SetName("g_nwindows_cent39");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent391120 = new TH1F("Graph_g_nwindows_cent391120","Graph",100,0,185.8);
   Graph_g_nwindows_cent391120->SetMinimum(1);
   Graph_g_nwindows_cent391120->SetMaximum(3424.511);
   Graph_g_nwindows_cent391120->SetDirectory(nullptr);
   Graph_g_nwindows_cent391120->SetStats(0);
   Graph_g_nwindows_cent391120->SetLineWidth(2);
   Graph_g_nwindows_cent391120->SetMarkerStyle(20);
   Graph_g_nwindows_cent391120->SetMarkerSize(1.2);
   Graph_g_nwindows_cent391120->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent391120->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent391120->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent391120->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent391120->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent391120->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent391120->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent391120->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent391120->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent391120->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent391120->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent391120->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent391120->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent391120->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent391120->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent391120->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent391120->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent391120->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent391120->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent391120->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent391120);
   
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
      tex = new TLatex(0.55,0.75,"78-80%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

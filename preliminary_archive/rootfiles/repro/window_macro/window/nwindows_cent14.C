#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent14()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8871,227.8704,3638.36);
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
   
   Double_t g_nwindows_cent14_fx1095[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent14_fy1095[8] = { 1528.32, 1451.519, 2634.152, 2249.977, 1819.778, 1389.651, 1020.892, 360.7515 };
   Double_t g_nwindows_cent14_fex1095[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent14_fey1095[8] = { 0, 0.0006974678, 0.007991564, 0.02384279, 0.03627161, 0.04495299, 0.05493334, 0.02378555 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent14_fx1095,g_nwindows_cent14_fy1095,g_nwindows_cent14_fex1095,g_nwindows_cent14_fey1095);
   gre->SetName("g_nwindows_cent14");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent141095 = new TH1F("Graph_g_nwindows_cent141095","Graph",100,0,185.8);
   Graph_g_nwindows_cent141095->SetMinimum(1);
   Graph_g_nwindows_cent141095->SetMaximum(3424.398);
   Graph_g_nwindows_cent141095->SetDirectory(nullptr);
   Graph_g_nwindows_cent141095->SetStats(0);
   Graph_g_nwindows_cent141095->SetLineWidth(2);
   Graph_g_nwindows_cent141095->SetMarkerStyle(20);
   Graph_g_nwindows_cent141095->SetMarkerSize(1.2);
   Graph_g_nwindows_cent141095->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent141095->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent141095->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent141095->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent141095->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent141095->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent141095->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent141095->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent141095->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent141095->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent141095->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent141095->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent141095->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent141095->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent141095->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent141095->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent141095->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent141095->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent141095->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent141095->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent141095);
   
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
      tex = new TLatex(0.55,0.75,"28-30%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

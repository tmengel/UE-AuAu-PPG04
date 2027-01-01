#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent7()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8489,227.8704,3638.144);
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
   
   Double_t g_nwindows_cent7_fx1088[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent7_fy1088[8] = { 1528.32, 1451.516, 2633.995, 2249.488, 1819.08, 1388.906, 1019.925, 360.4048 };
   Double_t g_nwindows_cent7_fex1088[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent7_fey1088[8] = { 0, 0.001701679, 0.01319017, 0.03960947, 0.05970298, 0.07135459, 0.08656869, 0.03607707 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent7_fx1088,g_nwindows_cent7_fy1088,g_nwindows_cent7_fex1088,g_nwindows_cent7_fey1088);
   gre->SetName("g_nwindows_cent7");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent71088 = new TH1F("Graph_g_nwindows_cent71088","Graph",100,0,185.8);
   Graph_g_nwindows_cent71088->SetMinimum(1);
   Graph_g_nwindows_cent71088->SetMaximum(3424.194);
   Graph_g_nwindows_cent71088->SetDirectory(nullptr);
   Graph_g_nwindows_cent71088->SetStats(0);
   Graph_g_nwindows_cent71088->SetLineWidth(2);
   Graph_g_nwindows_cent71088->SetMarkerStyle(20);
   Graph_g_nwindows_cent71088->SetMarkerSize(1.2);
   Graph_g_nwindows_cent71088->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent71088->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent71088->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent71088->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent71088->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent71088->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent71088->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent71088->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent71088->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent71088->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent71088->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent71088->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent71088->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent71088->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent71088->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent71088->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent71088->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent71088->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent71088->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent71088->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent71088);
   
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
      tex = new TLatex(0.55,0.75,"14-16%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

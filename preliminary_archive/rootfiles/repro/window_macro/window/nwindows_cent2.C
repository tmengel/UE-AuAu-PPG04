#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.7755,227.8704,3637.728);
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
   
   Double_t g_nwindows_cent2_fx1083[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent2_fy1083[8] = { 1528.32, 1451.502, 2633.694, 2248.594, 1817.846, 1387.617, 1018.258, 359.8124 };
   Double_t g_nwindows_cent2_fex1083[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent2_fey1083[8] = { 0, 0.003546496, 0.02000315, 0.05847664, 0.08715629, 0.1036723, 0.1256909, 0.05232863 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent2_fx1083,g_nwindows_cent2_fy1083,g_nwindows_cent2_fex1083,g_nwindows_cent2_fey1083);
   gre->SetName("g_nwindows_cent2");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent21083 = new TH1F("Graph_g_nwindows_cent21083","Graph",100,0,185.8);
   Graph_g_nwindows_cent21083->SetMinimum(1);
   Graph_g_nwindows_cent21083->SetMaximum(3423.803);
   Graph_g_nwindows_cent21083->SetDirectory(nullptr);
   Graph_g_nwindows_cent21083->SetStats(0);
   Graph_g_nwindows_cent21083->SetLineWidth(2);
   Graph_g_nwindows_cent21083->SetMarkerStyle(20);
   Graph_g_nwindows_cent21083->SetMarkerSize(1.2);
   Graph_g_nwindows_cent21083->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent21083->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent21083->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent21083->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent21083->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent21083->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent21083->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent21083->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent21083->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent21083->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent21083->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent21083->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent21083->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent21083->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent21083->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent21083->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent21083->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent21083->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent21083->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent21083->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent21083);
   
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
      tex = new TLatex(0.55,0.75,"4-6%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

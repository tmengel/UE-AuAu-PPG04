#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent5()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8226,227.8704,3637.995);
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
   
   Double_t g_nwindows_cent5_fx1086[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent5_fy1086[8] = { 1528.32, 1451.51, 2633.887, 2249.152, 1818.643, 1388.454, 1019.345, 360.1909 };
   Double_t g_nwindows_cent5_fex1086[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent5_fey1086[8] = { 0, 0.002696994, 0.01601249, 0.04744722, 0.07037667, 0.08405769, 0.1006185, 0.04203166 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent5_fx1086,g_nwindows_cent5_fy1086,g_nwindows_cent5_fex1086,g_nwindows_cent5_fey1086);
   gre->SetName("g_nwindows_cent5");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent51086 = new TH1F("Graph_g_nwindows_cent51086","Graph",100,0,185.8);
   Graph_g_nwindows_cent51086->SetMinimum(1);
   Graph_g_nwindows_cent51086->SetMaximum(3424.054);
   Graph_g_nwindows_cent51086->SetDirectory(nullptr);
   Graph_g_nwindows_cent51086->SetStats(0);
   Graph_g_nwindows_cent51086->SetLineWidth(2);
   Graph_g_nwindows_cent51086->SetMarkerStyle(20);
   Graph_g_nwindows_cent51086->SetMarkerSize(1.2);
   Graph_g_nwindows_cent51086->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent51086->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent51086->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent51086->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent51086->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent51086->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent51086->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent51086->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent51086->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent51086->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent51086->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent51086->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent51086->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent51086->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent51086->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent51086->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent51086->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent51086->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent51086->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent51086->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent51086);
   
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
      tex = new TLatex(0.55,0.75,"10-12%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent9()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8652,227.8704,3638.236);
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
   
   Double_t g_nwindows_cent9_fx1090[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent9_fy1090[8] = { 1528.32, 1451.517, 2634.062, 2249.695, 1819.393, 1389.267, 1020.383, 360.5687 };
   Double_t g_nwindows_cent9_fex1090[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent9_fey1090[8] = { 0, 0.001387658, 0.01116798, 0.03324958, 0.04947523, 0.05864542, 0.07150485, 0.03057562 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent9_fx1090,g_nwindows_cent9_fy1090,g_nwindows_cent9_fex1090,g_nwindows_cent9_fey1090);
   gre->SetName("g_nwindows_cent9");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent91090 = new TH1F("Graph_g_nwindows_cent91090","Graph",100,0,185.8);
   Graph_g_nwindows_cent91090->SetMinimum(1);
   Graph_g_nwindows_cent91090->SetMaximum(3424.281);
   Graph_g_nwindows_cent91090->SetDirectory(nullptr);
   Graph_g_nwindows_cent91090->SetStats(0);
   Graph_g_nwindows_cent91090->SetLineWidth(2);
   Graph_g_nwindows_cent91090->SetMarkerStyle(20);
   Graph_g_nwindows_cent91090->SetMarkerSize(1.2);
   Graph_g_nwindows_cent91090->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent91090->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent91090->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent91090->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent91090->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent91090->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent91090->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent91090->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent91090->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent91090->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent91090->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent91090->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent91090->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent91090->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent91090->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent91090->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent91090->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent91090->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent91090->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent91090->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent91090);
   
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
      tex = new TLatex(0.55,0.75,"18-20%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

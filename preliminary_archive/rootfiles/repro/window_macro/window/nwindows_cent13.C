#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent13()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8864,227.8704,3638.356);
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
   
   Double_t g_nwindows_cent13_fx1094[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent13_fy1094[8] = { 1528.32, 1451.52, 2634.149, 2249.974, 1819.782, 1389.691, 1020.927, 360.7744 };
   Double_t g_nwindows_cent13_fex1094[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent13_fey1094[8] = { 0, 0, 0.007931903, 0.02297671, 0.03425106, 0.04019028, 0.0486642, 0.0201595 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent13_fx1094,g_nwindows_cent13_fy1094,g_nwindows_cent13_fex1094,g_nwindows_cent13_fey1094);
   gre->SetName("g_nwindows_cent13");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent131094 = new TH1F("Graph_g_nwindows_cent131094","Graph",100,0,185.8);
   Graph_g_nwindows_cent131094->SetMinimum(1);
   Graph_g_nwindows_cent131094->SetMaximum(3424.394);
   Graph_g_nwindows_cent131094->SetDirectory(nullptr);
   Graph_g_nwindows_cent131094->SetStats(0);
   Graph_g_nwindows_cent131094->SetLineWidth(2);
   Graph_g_nwindows_cent131094->SetMarkerStyle(20);
   Graph_g_nwindows_cent131094->SetMarkerSize(1.2);
   Graph_g_nwindows_cent131094->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent131094->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent131094->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent131094->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent131094->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent131094->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent131094->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent131094->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent131094->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent131094->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent131094->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent131094->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent131094->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent131094->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent131094->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent131094->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent131094->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent131094->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent131094->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent131094->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent131094);
   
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
      tex = new TLatex(0.55,0.75,"26-28%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

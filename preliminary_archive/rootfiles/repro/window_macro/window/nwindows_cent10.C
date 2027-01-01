#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8705,227.8704,3638.266);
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
   
   Double_t g_nwindows_cent10_fx1091[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent10_fy1091[8] = { 1528.32, 1451.519, 2634.084, 2249.757, 1819.473, 1389.337, 1020.488, 360.6154 };
   Double_t g_nwindows_cent10_fex1091[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent10_fey1091[8] = { 0, 0.0009846025, 0.01055286, 0.03198336, 0.04818159, 0.05742024, 0.06931914, 0.02899194 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent10_fx1091,g_nwindows_cent10_fy1091,g_nwindows_cent10_fex1091,g_nwindows_cent10_fey1091);
   gre->SetName("g_nwindows_cent10");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent101091 = new TH1F("Graph_g_nwindows_cent101091","Graph",100,0,185.8);
   Graph_g_nwindows_cent101091->SetMinimum(1);
   Graph_g_nwindows_cent101091->SetMaximum(3424.309);
   Graph_g_nwindows_cent101091->SetDirectory(nullptr);
   Graph_g_nwindows_cent101091->SetStats(0);
   Graph_g_nwindows_cent101091->SetLineWidth(2);
   Graph_g_nwindows_cent101091->SetMarkerStyle(20);
   Graph_g_nwindows_cent101091->SetMarkerSize(1.2);
   Graph_g_nwindows_cent101091->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent101091->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent101091->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent101091->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent101091->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent101091->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent101091->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent101091->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent101091->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent101091->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent101091->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent101091->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent101091->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent101091->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent101091->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent101091->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent101091->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent101091->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent101091->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent101091->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent101091);
   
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
      tex = new TLatex(0.55,0.75,"20-22%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

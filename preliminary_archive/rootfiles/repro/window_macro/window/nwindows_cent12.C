#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8798,227.8704,3638.319);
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
   
   Double_t g_nwindows_cent12_fx1093[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent12_fy1093[8] = { 1528.32, 1451.519, 2634.122, 2249.866, 1819.614, 1389.48, 1020.679, 360.6695 };
   Double_t g_nwindows_cent12_fex1093[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent12_fey1093[8] = { 0, 0.0009850489, 0.009127539, 0.02883753, 0.04437369, 0.05427104, 0.06580964, 0.02903201 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent12_fx1093,g_nwindows_cent12_fy1093,g_nwindows_cent12_fex1093,g_nwindows_cent12_fey1093);
   gre->SetName("g_nwindows_cent12");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent121093 = new TH1F("Graph_g_nwindows_cent121093","Graph",100,0,185.8);
   Graph_g_nwindows_cent121093->SetMinimum(1);
   Graph_g_nwindows_cent121093->SetMaximum(3424.359);
   Graph_g_nwindows_cent121093->SetDirectory(nullptr);
   Graph_g_nwindows_cent121093->SetStats(0);
   Graph_g_nwindows_cent121093->SetLineWidth(2);
   Graph_g_nwindows_cent121093->SetMarkerStyle(20);
   Graph_g_nwindows_cent121093->SetMarkerSize(1.2);
   Graph_g_nwindows_cent121093->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent121093->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent121093->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent121093->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent121093->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent121093->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent121093->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent121093->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent121093->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent121093->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent121093->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent121093->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent121093->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent121093->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent121093->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent121093->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent121093->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent121093->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent121093->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent121093->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent121093);
   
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
      tex = new TLatex(0.55,0.75,"24-26%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent30()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9071,227.8704,3638.474);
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
   
   Double_t g_nwindows_cent30_fx1111[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent30_fy1111[8] = { 1528.32, 1451.52, 2634.234, 2250.22, 1820.131, 1390.046, 1021.397, 360.9432 };
   Double_t g_nwindows_cent30_fex1111[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent30_fey1111[8] = { 0, 0, 0.001975293, 0.006878057, 0.0100478, 0.012972, 0.01612355, 0.006698817 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent30_fx1111,g_nwindows_cent30_fy1111,g_nwindows_cent30_fex1111,g_nwindows_cent30_fey1111);
   gre->SetName("g_nwindows_cent30");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent301111 = new TH1F("Graph_g_nwindows_cent301111","Graph",100,0,185.8);
   Graph_g_nwindows_cent301111->SetMinimum(1);
   Graph_g_nwindows_cent301111->SetMaximum(3424.505);
   Graph_g_nwindows_cent301111->SetDirectory(nullptr);
   Graph_g_nwindows_cent301111->SetStats(0);
   Graph_g_nwindows_cent301111->SetLineWidth(2);
   Graph_g_nwindows_cent301111->SetMarkerStyle(20);
   Graph_g_nwindows_cent301111->SetMarkerSize(1.2);
   Graph_g_nwindows_cent301111->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent301111->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent301111->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent301111->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent301111->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent301111->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent301111->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent301111->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent301111->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent301111->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent301111->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent301111->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent301111->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent301111->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent301111->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent301111->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent301111->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent301111->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent301111->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent301111->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent301111);
   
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
      tex = new TLatex(0.55,0.75,"60-62%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

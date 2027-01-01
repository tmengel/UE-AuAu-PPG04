#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.7508,227.8704,3637.588);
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
   
   Double_t g_nwindows_cent1_fx1082[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent1_fy1082[8] = { 1528.32, 1451.481, 2633.593, 2248.337, 1817.537, 1387.313, 1017.845, 359.6475 };
   Double_t g_nwindows_cent1_fex1082[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent1_fey1082[8] = { 0, 0.00523994, 0.02269824, 0.06319276, 0.09200947, 0.1086506, 0.1318908, 0.0556582 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent1_fx1082,g_nwindows_cent1_fy1082,g_nwindows_cent1_fex1082,g_nwindows_cent1_fey1082);
   gre->SetName("g_nwindows_cent1");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent11082 = new TH1F("Graph_g_nwindows_cent11082","Graph",100,0,185.8);
   Graph_g_nwindows_cent11082->SetMinimum(1);
   Graph_g_nwindows_cent11082->SetMaximum(3423.671);
   Graph_g_nwindows_cent11082->SetDirectory(nullptr);
   Graph_g_nwindows_cent11082->SetStats(0);
   Graph_g_nwindows_cent11082->SetLineWidth(2);
   Graph_g_nwindows_cent11082->SetMarkerStyle(20);
   Graph_g_nwindows_cent11082->SetMarkerSize(1.2);
   Graph_g_nwindows_cent11082->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent11082->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent11082->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent11082->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent11082->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent11082->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent11082->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent11082->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent11082->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent11082->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent11082->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent11082->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent11082->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent11082->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent11082->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent11082->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent11082->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent11082->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent11082->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent11082->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent11082);
   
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
      tex = new TLatex(0.55,0.75,"2-4%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
